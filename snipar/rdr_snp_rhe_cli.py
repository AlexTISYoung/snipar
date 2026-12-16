"""Use the same variant and transmission decisions for exact and randomized SNP fits."""
import json
import tempfile
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from . import rdr, rdr_inputs
from .rdr_snp_bundle import load_bundle, validated_exclusions
from .rdr_snp_fit import add_se_options, fitted_se_enabled, write_fitted
from .tables import write_table
from .rdr_snp_rhe import RandomizedFit


def add_arguments(parser):
    from .rdr_liability import add_arguments as add_scale_arguments

    add_scale_arguments(parser)
    parser.add_argument("--phenotypes", "--phenofile", type=Path, required=True)
    parser.add_argument("--pheno", "--phen", "--trait", dest="trait", required=True)
    rdr_inputs.add_sample_options(parser)
    parser.add_argument("--covariates", nargs="*", default=[])
    parser.add_argument("--common-bins", nargs="+", default=[], help="Optional named sum. A single panel already reports snp_sum")
    parser.add_argument("--rare-bins", nargs="+", default=[])
    parser.add_argument("--design", type=Path, help="Optional matched IBD design. Also give --grm")
    parser.add_argument("--grm", type=Path, help="Observed diploid IBD matrix matched to --design")
    parser.add_argument(
        "--ibd-anchor",
        choices=("joint12", "joint12-native"),
        help="Use the pooled IBD equation for this trait (joint12-native, default) or fixed pilot (joint12)",
    )
    parser.add_argument(
        "--between-only",
        action="store_true",
        help="Omit the within-family marker distances. Retain the full IBD score",
    )
    parser.add_argument(
        "--also-snp-only",
        action="store_true",
        help="Also remove the IBD term and refit on the identical roster",
    )
    parser.add_argument(
        "--probes", type=int, default=128, help="Number of random vectors (minimum 16, default 128)"
    )
    parser.add_argument("--seed", type=int, default=81721)
    add_se_options(parser, randomized=True)
    parser.add_argument(
        "--component-se-probes",
        type=int,
        default=128,
        help="Independent probes for the fitted SEs (default 128)",
    )
    parser.add_argument("--component-se-seed", type=int, default=87131)
    parser.add_argument(
        "--fitted-score-weights",
        action="store_true",
        help="Also compare fitted weights. Incompatible with --working-se",
    )
    parser.add_argument(
        "--precision",
        choices=("single", "double"),
        default="double",
        help="Precision for marker or matrix products. Accumulated products use float64",
    )


class Pilot:
    """Stream a single measured trait through the marker builder."""

    def __init__(self, args):
        self.args = args
        if bool(args.design) != bool(args.grm):
            raise ValueError("A joint fit needs both --design and --grm")
        if getattr(args, "ibd_anchor", None) is not None and not args.design:
            raise ValueError("--ibd-anchor requires a joint fit")
        if args.also_snp_only and not args.design:
            raise ValueError("--also-snp-only requires a joint fit")
        self.fitted = fitted_se_enabled(args)
        if args.fitted_score_weights and not self.fitted:
            raise ValueError("--fitted-score-weights is incompatible with --working-se")
        self.anchor = None

    def start(self, roster, names):
        a = self.args
        selected = list(a.common_bins) + list(a.rare_bins)
        if len(selected) != len(set(selected)) or not set(selected) <= set(names):
            raise ValueError("Choose distinct and disjoint --rare-bins and --common-bins")
        if roster.dependency_block_conflicts:
            raise ValueError(
                "Families connected through close relationships have different pedigree blocks"
            )
        y, x = rdr.phenotypes(SimpleNamespace(ids=roster.ids), a.phenotypes, a.trait, a.covariates, **rdr_inputs.sample_options(a))
        self.keep = keep = np.flatnonzero(np.isfinite(y) & np.isfinite(x).all(axis=1))
        if not len(keep):
            raise ValueError("No complete phenotype and covariate records")
        family = roster.family[keep]
        from . import rdr_liability

        binary, self.binary_counts = rdr_liability.single(a, y[keep], x[keep])
        self.liability = None
        ibd = None
        if a.design:
            from .rdr_snp_ibd import IBDAnchor

            full = IBDAnchor(
                a.design,
                a.grm,
                compressed_working_gram=True,
                anchor=getattr(a, "ibd_anchor", None) or "joint12-native",
            )
            full.validate_roster(roster.ids[keep], family, roster.block[keep])
            kin, score, self.anchor = full.for_roster(
                roster.ids[keep], y[keep], x[keep], family, lazy=True, matrix_free=True
            )
            self.anchor["materialized"] = False
            ibd = kin, score
        se = (a.component_se_probes, a.component_se_seed) if self.fitted else None
        self.fit = RandomizedFit(
            y[keep],
            x[keep],
            family,
            names,
            excluded=roster.exclusions,
            ibd=ibd,
            probes=a.probes,
            seed=a.seed,
            precision=a.precision,
            between_only=a.between_only,
            fitted_se=se,
            _orthogonal_check=len(keep) <= min(a.probes, 1024),
        )

        if binary is not None:
            i, j = rdr_liability.full_sibling_pairs(family)
            resid = self.fit.e[np.argsort(self.fit.sort)]
            product = resid[i] @ resid[j] / (self.fit.vp * len(i)) if len(i) else 0.0
            self.liability = rdr_liability.profile(binary, (i, j), product)

    def add(self, name, x, z, major):
        # Include unmeasured siblings in the construction of Z upstream.
        self.fit.add(name, x[:, self.keep], z[:, self.keep], major=major)

    def save(self, directory, replay=None):
        a = self.args

        def measured(consumer):
            def subset(name, x, z, base):
                consumer(name, x[:, self.keep], z[:, self.keep], base)

            replay(subset)

        h, qc = self.fit.finish(
            a.common_bins,
            a.also_snp_only,
            rare=a.rare_bins,
            replay=measured if self.fitted and replay is not None else None,
            reweight=a.fitted_score_weights,
            liability=self.liability,
        )
        if self.binary_counts:
            qc["binary_outcome"] = self.binary_counts
        if self.fitted:
            write_fitted(directory, qc["fitted_component_se"])
        if self.anchor is not None:
            # The native equation must recover the standalone GRDR fit.
            # The fixed pilot deliberately uses one score across traits.
            h2 = qc["numerators"][0] / qc["vp"]
            if self.anchor["label"] == "joint12-native":
                if not np.isclose(h2, self.anchor["h2"], atol=2.0e-5, rtol=2.0e-5):
                    raise ValueError("The IBD score does not reproduce the fitted GRDR estimate")
                qc["native_ibd_h2"] = h2
            else:
                qc["fixed_ibd_h2"] = h2
            qc["ibd_reference"] = self.anchor
        qc["trait"] = a.trait
        qc["covariates"] = list(a.covariates)
        qc["sampling_model"] = "fitted_genomic" if self.fitted else "sibship_working"
        qc["estimates_sampling_model"] = "sibship_working"
        qc["requested_probes"] = a.probes
        if self.fit.matrices is None:
            qc["marker_scans"] = 1 + int(self.fitted) + int(getattr(a, "family_ld", False) or getattr(a, "study_ld", False))
        qc["max_numerical_over_sampling"] = max(
            (v["numerical_over_sampling"] or 0.0) for v in qc["working_rows"]
        )
        write_table(directory / "estimates.tsv", qc["working_rows"])
        tables = ["working", "numerical"]
        if "liability_covariance" in qc:
            tables.extend(["liability", "liability_numerical"])
        for kind in tables:
            rows = [
                dict(parameter=key, **dict(zip(h, row))) for key, row in zip(h, qc[kind + "_covariance"])
            ]
            write_table(directory / (kind + "_covariance.tsv"), rows)

        def convert(v):
            if isinstance(v, np.generic):
                return v.item()
            raise TypeError(type(v).__name__)

        (directory / "fit.json").write_text(
            json.dumps(qc, indent=2, default=convert, allow_nan=False) + "\n"
        )
        return dict(
            file="estimates.tsv",
            sampling_se_file="fitted_components.tsv" if self.fitted else "estimates.tsv",
            diagnostics="fit.json",
            measured=qc["n"],
            max_numerical_over_sampling=qc["max_numerical_over_sampling"],
        )


def fit_matrices(args):
    """Run the regular phenotype and inference pipeline on a snp-grm bundle."""
    out = Path(args.out)
    if out.exists():
        raise FileExistsError(out)
    pilot = Pilot(args)
    root = args.matrices
    source, ids, family, blocks, bins = load_bundle(root)
    exclusions = validated_exclusions(root, source, ids, family, blocks, args.pedigree)
    if source.get("children", len(ids)) != len(ids):
        raise ValueError("Matrix roster does not match the manifest")
    roster = SimpleNamespace(
        ids=ids, family=family, block=blocks, exclusions=exclusions,
        dependency_block_conflicts=source.get("dependency_block_conflicts", 0),
    )
    counts = {item["name"]: int(item["markers"]) for item in source["bins"]}
    pilot.start(roster, [name for name, _, _ in bins])
    pilot.fit.use_matrices(bins, counts, pilot.keep)
    # Carry forward build settings and marker counts, not paths to individual
    # data or diagnostics that would falsely imply a new marker scan.
    fields = ("samples", "families_by_typed_parents", "marker_weight_source",
              "min_maf", "min_call_rate", "duo_het_below", "callable_mask_applied",
              "parental_origin", "copy_reference", "qc")
    manifest = {key: source[key] for key in fields if key in source}
    manifest.update(
        format="snipar-randomized-fit-v1", input_mode="matrices", children=len(ids),
        variants_read=0, source_variants_read=source.get("variants_read"),
        bins=[{key: value for key, value in item.items() if key not in ("K", "Q", "updates")}
              for item in source["bins"]],
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        stage = Path(tmp) / "result"
        stage.mkdir()
        manifest["result"] = pilot.save(stage)
        (stage / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
        stage.rename(out)
    return manifest


def print_result(manifest, out):
    result = manifest["result"]
    maximum = result["max_numerical_over_sampling"]
    print(f"Randomized fit for {result['measured']} offspring. "
          f"Largest numerical SE is {maximum:.3g} working SEs.")
    if result["sampling_se_file"] != result["file"]:
        print("Estimates and fitted genomic SEs:", Path(out) / result["sampling_se_file"])
    print("Estimates, working SEs and numerical SEs:", Path(out) / result["file"])
    if maximum > .1:
        print("Integration noise exceeds 0.1 working SE for at least one estimate. "
              "Increase --probes and compare an independent seed, or use the exact fit.")
