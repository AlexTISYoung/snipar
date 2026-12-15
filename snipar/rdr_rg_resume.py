"""Optional, local restart files for large pairwise trait panels."""
import hashlib
import json
from pathlib import Path
import tempfile

from . import rdr_inputs


def _digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for buf in iter(lambda: f.read(2**20), b""):
            h.update(buf)
    return h.hexdigest()


def _encoded(x):
    return json.dumps(x, ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode()


def signature(args, root, metadata):
    """Include every data source, version of the analysis and scientific option.

    A single streaming pass over the input files avoids stale reuse when a
    matrix changes in place. No paths, participant vectors or marker data are
    written to the restart directory. Workspace limits may change on a retry.
    """
    files = [root / "manifest.json", Path(args.phenotypes)]
    files.extend(Path(f) for f in rdr_inputs.sample_options(args).values() if f is not None)
    files.extend(root / metadata[k] for k in ("pedigree", "excluded_families", "ids", "families", "blocks"))
    for item in metadata["bins"]:
        files += [root / item["K"], root / item["Q"]]
    prevalence = getattr(args, "population_prevalences", None)
    if prevalence is not None:
        files.append(Path(prevalence))
    from .rdr_liability import adjustment_path

    manifest = adjustment_path(args.phenotypes)
    if manifest is not None:
        files.append(manifest)
    if args.pairs:
        files.append(Path(args.pairs))
    if args.design:
        db = Path(args.design)
        if Path(str(db) + "-wal").exists():
            raise ValueError("Finish writing the IBD design before checkpointing")
        files.extend([db, Path(args.grm)])
    here = Path(__file__).resolve().parent
    files.extend(sorted(here.glob("rdr*.py")))
    files.extend(sorted((here / "rdr_power").glob("*.py")))
    fields = (
        "traits",
        "covariates",
        "target",
        "seed",
        "trace_probes",
        "complete_cases",
        "between_only",
        "distance_covariates",
        "variance_covariates",
        "strict",
    )
    settings = [getattr(args, k) for k in fields] + [getattr(args, "no_liability", False)]
    records = [bool(args.design), bool(args.pairs), settings, [_digest(p) for p in files]]
    return hashlib.sha256(_encoded(records)).hexdigest()


class Checkpoints:
    """Atomically store one aggregate per completed analysis roster."""

    def __init__(self, directory, analysis):
        self.root = Path(directory)
        self.root.mkdir(exist_ok=True, parents=True, mode=0o700)
        self.analysis = analysis
        stamp = self.root / "analysis.sha256"
        if not stamp.exists():
            if any(self.root.iterdir()):
                raise ValueError("Specify an empty or matching checkpoint directory")
            with stamp.open("x") as h:
                h.write(analysis + "\n")
        if stamp.read_text().strip() != analysis:
            raise ValueError(
                "Checkpoint inputs, software or analysis options changed. Choose a new --checkpoint-dir"
            )

    def path(self, group):
        return self.root / f"roster-{group:06d}.json"

    def save(self, records, qc):
        dest = self.path(qc["group"])
        payload = [self.analysis, records, qc]
        checksum = hashlib.sha256(_encoded(payload)).hexdigest()
        with tempfile.TemporaryDirectory(dir=self.root) as tmp:
            new = Path(tmp) / "roster.json"
            new.write_bytes(_encoded([checksum, payload]))
            new.replace(dest)

    def restore(self, group, n, pairs):
        src = self.path(group)
        if not src.exists():
            return None
        try:
            checksum, payload = json.loads(src.read_bytes())
            if checksum != hashlib.sha256(_encoded(payload)).hexdigest():
                raise ValueError
            analysis, records, qc = payload
            got = [(r["trait1"], r["trait2"]) for r in records + qc["omitted"]]
            if (
                analysis != self.analysis
                or qc["group"] != group
                or qc["n"] != n
                or sorted(got) != sorted(pairs)
            ):
                raise ValueError
        except (ValueError, TypeError, KeyError, IndexError) as exc:
            raise ValueError(
                f"Invalid checkpoint for roster {group}. Choose a new --checkpoint-dir"
            ) from exc
        return records, qc
