"""Choose the numerical solver for one measured sibling-contrast roster.

The policy is a resource heuristic, not a change to the estimating equations.
It never substitutes an HE score for a missing or failed likelihood.
"""
from dataclasses import dataclass

from numpy.linalg import LinAlgError

from .. import resources
from .lanczos import Settings


def workspace_bytes(d, rank, *, pairs, external_nnz, sparse, settings):
    """Conservative working estimates, excluding the already loaded design.

    Exact: packed scores, projected matrix, rotations, eigenvectors and LAPACK
    work arrays. Iterative: CSR reduction/merges or two dense arrays, retained
    Krylov steps, probe actions and projected fixed effects. These are planning
    estimates, not peak RSS bounds (e.g. a single large sibship can fill in).
    """
    if d == 0:
        return 0, 0
    exact = 8 * (7 * d * d + (4 * rank + 64) * d)
    project = (96 * (pairs + d) + 24 * external_nnz) if sparse else 16 * d * d
    width = (settings.probes + 1) * (settings.depth + 14) + 10 * rank + 64
    iterative = project + 8 * (width * d + 3 * (settings.probes + 1) * settings.depth**2)
    return exact, iterative


@dataclass(frozen=True)
class Plan:
    request: str
    settings: Settings | None
    sparse: bool
    reason: str
    exact_bytes: int
    iterative_bytes: int
    headroom_bytes: int
    residual_dimension: int

    def report(self):
        return dict(
            requested=self.request,
            selected="controlled_lanczos" if self.settings else "exact",
            reason=self.reason,
            storage="csr" if self.sparse else "dense",
            residual_dimension=self.residual_dimension,
            exact_workspace_bytes=self.exact_bytes,
            iterative_workspace_bytes=self.iterative_bytes,
        )


def choose(d, rank, pairs, external_nnz=0, *, request="auto", budget=None):
    """Compare the residual dimension with the cost of a block of products.

    For a dense kernel each probe step costs O(d^2), against O(d^3)
    diagonalization and score lifting. With sparse sharing the product cost
    falls, but setup, projection and probe storage are still substantial.
    Keep small systems exact, including explicit Lanczos on tiny rosters.
    """
    cfg = request if isinstance(request, Settings) else Settings()
    if request not in ("auto", None, "exact") and not isinstance(request, Settings):
        raise ValueError("Expected auto, exact or Lanczos settings")
    mode = "lanczos" if isinstance(request, Settings) else ("exact" if request is None else request)
    df = d - rank
    sparse = 16 * pairs < d * d and 8 * external_nnz < d * d
    exact, iterative = workspace_bytes(
        d, rank, pairs=pairs, external_nnz=external_nnz, sparse=sparse, settings=cfg
    )
    headroom = resources.get_memory_budget() if budget is None else budget
    # Guard the dense sweep against requesting more memory than the user
    # has. A manual choice pins the algorithm, not the machine allocation.
    small = df <= max(256, cfg.probes, cfg.depth)
    crossover = cfg.probes * cfg.depth * (1 if sparse else 2)
    if mode == "exact" or small:
        use, reason = False, ("explicit_exact" if mode == "exact" else "small_contrast")
    elif mode == "lanczos":
        use, reason = True, "explicit_lanczos"
    elif exact > headroom:
        use, reason = True, "exact_exceeds_memory"
    elif df >= crossover and iterative <= headroom:
        use, reason = True, ("sparse_products" if sparse else "dense_products")
    else:
        use, reason = False, ("smaller_exact_work" if df < crossover else "iterative_exceeds_memory")
    needed = iterative if use else exact
    if needed > headroom:
        solver = "Lanczos" if use else "exact"
        raise MemoryError(
            f"Estimated {solver} workspace for {d:,} sibling contrasts is "
            f"{needed / 2**20:,.1f} MiB, with {headroom / 2**20:,.1f} MiB available. "
            "Free memory, increase the job allocation or use --contrast-solver auto."
        )
    return Plan(mode, cfg if use else None, sparse and use, reason, exact, iterative, headroom, df)


def solve(plan, exact, iterative):
    """Run the selected calculation and permit bounded recovery in auto mode.

    Retry a poor quadrature diagnostic with more steps or probes if possible.
    Recover with the exact likelihood only if the workspace still fits.
    Log each failed check. Never return a fit which failed a diagnostic.
    """
    report = plan.report()
    failures = []
    if plan.settings is not None:
        cfg = plan.settings
        while True:
            try:
                fit = iterative(cfg)
                break
            except (ArithmeticError, LinAlgError) as error:
                if plan.request != "auto":
                    raise
                failures.append(dict(depth=cfg.depth, probes=cfg.probes, reason=str(error)))
                issue = getattr(error, "issue", None)
            headroom = min(plan.headroom_bytes, resources.get_memory_budget())
            if len(failures) == 1 and issue in {"depth", "probes", "both"}:
                larger = Settings(
                    depth=cfg.depth * (2 if issue != "probes" else 1),
                    probes=cfg.probes * (2 if issue != "depth" else 1),
                    seed=cfg.seed,
                )
                # The original probe workspace has been released on unwinding.
                factor = (larger.depth * larger.probes) // (cfg.depth * cfg.probes)
                if plan.iterative_bytes * factor <= headroom:
                    cfg = larger
                    continue
            if plan.exact_bytes > headroom:
                raise ArithmeticError(
                    f"Automatic sibling-contrast calculation failed ({failures[-1]['reason']}). "
                    f"Exact fallback needs about {plan.exact_bytes / 2**20:,.1f} MiB, "
                    f"with {headroom / 2**20:,.1f} MiB available. Increase the memory allocation."
                )
            fit = exact()
            report["fallback"] = "exact"
            break
    else:
        fit = exact()
        if fit is not None and plan.request == "lanczos":
            fit["method"] = "exact_small_contrast"
    if failures:
        report["failed_checks"] = failures
    if fit is not None:
        report["used"] = fit.setdefault("method", "exact")
    else:
        report["used"] = "unidentified"
    return fit, report
