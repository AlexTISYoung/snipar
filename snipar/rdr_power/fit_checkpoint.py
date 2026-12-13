"""Save successful full and delete-group fits for a matching RDR analysis."""
import hashlib
import json
import os
import sys
import tempfile
from pathlib import Path

import numpy as np
import scipy


def _digest(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        while chunk := stream.read(4 * 1024**2):
            digest.update(chunk)
    return digest.hexdigest()


def _stamp(path, sidecar):
    try:
        stat = path.stat()
    except FileNotFoundError:
        if sidecar:
            return None
        raise
    if sidecar and not stat.st_size:
        return None
    return (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)


def _encode(obj):
    return json.dumps(obj, allow_nan=False, separators=(",", ":")).encode("utf-8")


class FitCheckpoints:
    def __init__(self, args, joint12):
        paths = {}
        options = {"joint12": joint12}
        for name, value in sorted(vars(args).items()):
            if name in {"out", "fit_checkpoints", "jackknife_workers", "jackknife_memory_gib",
                        "save_jackknife_components", "interval_se", "moderators", "moderator", "imputed",
                        "posterior_covariance", "parental_pgs", "duo_independent", "moderator_center"}:
                continue
            if isinstance(value, Path):
                paths[name] = value
            else:
                options[name] = value
        if "phenotypes" in paths:
            from ..rdr_liability import adjustment_path
            manifest = adjustment_path(paths["phenotypes"])
            if manifest is not None:
                paths["adjustment_manifest"] = manifest
        for suffix in ("-wal", "-journal"):
            paths["design" + suffix] = Path(str(args.design) + suffix)
        self.inputs = [(path, name in {"design-wal", "design-journal"}) for name, path in paths.items()]
        self.stamps = self._stamps()
        files = {name: _digest(path) for (name, path), stamp in zip(paths.items(), self.stamps)
                 if stamp is not None}
        package = Path(__file__).resolve().parents[1]
        sources = sorted({*package.glob("rdr*.py"), *(package/"rdr_power").glob("*.py"),
                          package/"resources.py"})
        versions = [sys.version, np.__version__, scipy.__version__]
        source = {p.relative_to(package).as_posix(): _digest(p) for p in sources}
        self.key = hashlib.sha256(_encode([options, files, source, versions])).hexdigest()
        self.check_inputs()
        self.folder = args.fit_checkpoints / self.key
        self.folder.mkdir(parents=True, exist_ok=True, mode=0o700)

    def _stamps(self):
        return [_stamp(path, sidecar) for path, sidecar in self.inputs]

    def check_inputs(self):
        if self._stamps() != self.stamps:
            raise RuntimeError("RDR inputs changed during a checkpointed fit. Restart on stable inputs.")

    def fit(self, roster, calculate):
        self.check_inputs()
        path = self.folder / (roster + ".json")
        if path.is_file():
            try:
                saved = json.loads(path.read_bytes())
                result = saved["result"]
                digest = hashlib.sha256(_encode([self.key, roster, result])).hexdigest()
                if saved["sha256"] == digest:
                    return result
            except (KeyError, TypeError, ValueError):
                pass
            print(f"Recomputing damaged fit checkpoint for {roster}", file=sys.stderr)
        result = calculate()
        self.check_inputs()
        digest = hashlib.sha256(_encode([self.key, roster, result])).hexdigest()
        temp = None
        try:
            with tempfile.NamedTemporaryFile("wb", dir=self.folder, delete=False) as stream:
                temp = Path(stream.name)
                stream.write(_encode({"sha256": digest, "result": result}))
                stream.flush()
                os.fsync(stream.fileno())
            os.replace(temp, path)
        finally:
            if temp is not None:
                temp.unlink(missing_ok=True)
        return result
