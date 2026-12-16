"""Private, job-scoped replay of the screened calls used for internal LD."""
from array import array
import errno
import io
from pathlib import Path
import shutil
import sys
import tempfile
import zlib

import numpy as np

from .packed_calls import pack_calls, unpack_calls


def _codec():
    # Use the same dependency as the BGEN reader, with a stdlib fallback.
    if sys.version_info >= (3, 14):
        from compression import zstd

        return "zstd", lambda b: zstd.compress(b, level=1), zstd.decompress
    try:
        import zstandard
    except ImportError:
        return "zlib", lambda b: zlib.compress(b, 1), zlib.decompress
    return ("zstd", zstandard.ZstdCompressor(level=1).compress,
            zstandard.ZstdDecompressor().decompress)


def _pack(calls, keep):
    values = calls if keep.all() else calls[keep]
    packed = np.empty((len(values), (values.shape[1] + 3) // 4), np.uint8)
    pack_calls(values, packed)
    return packed


class LDCache:
    """Write one compressed frame per nonempty reader block, in input order.

    The file handle never leaves this fit. Only the frame index is held in
    RAM. A full scratch volume may switch the fit back to its original source
    before replay starts. Other I/O errors and invalid frames are fatal.
    """

    def __init__(self, directory, output_parent, matrix_bytes, can_reopen):
        self.directory = Path(directory)
        self.reserve = 1024**3
        if self.directory.stat().st_dev == Path(output_parent).stat().st_dev:
            self.reserve += matrix_bytes
        self.can_reopen = can_reopen
        self.file = None
        self.lengths = array("Q")
        self.checksums = array("I")
        self.next_check = 0
        codec, self.compress, self.decompress = _codec()
        self.stats = dict(used=False, codec=codec, bytes=0, variants=0, replays=0)

    def __enter__(self):
        if self.check_space():
            try:
                # Anonymous scratch on POSIX, including on interruption.
                self.file = tempfile.TemporaryFile(dir=self.directory, buffering=0)
            except OSError as exc:
                self._disk_error(exc)
        return self

    def __exit__(self, *_):
        if self.file is not None:
            self.file.close()

    def _disk_error(self, exc):
        if exc.errno not in (errno.ENOSPC, errno.EDQUOT) or not self.can_reopen:
            raise exc
        if self.file is not None:
            self.file.close()
            self.file = None
        self.stats["fallback"] = "insufficient_space"
        print("Warning: insufficient LD cache space. Reopening the genotype input for fitting. "
              "Use --ld-cache-dir on a larger scratch volume to cache calls.", file=sys.stderr)

    def check_space(self):
        if shutil.disk_usage(self.directory).free < self.reserve:
            self._disk_error(OSError(errno.ENOSPC, "Insufficient scratch for LD cache and output"))
            return False
        self.next_check = self.stats["bytes"] + 64 * 1024**2
        return True

    def write(self, d, tc, ids, chrom, nc, freq, maf, cm, keep):
        if self.file is None:
            return
        if self.stats["bytes"] >= self.next_check and not self.check_space():
            return
        # Store just the resolved one-parent transmission, including its
        # unsupported state. The unused parental haplotypes are unnecessary.
        data = dict(d=_pack(d, keep), ids=ids[keep], chrom=chrom[keep],
                    nc=nc[keep], freq=freq[keep], maf=maf[keep])
        if tc is not None:
            data["tc"] = _pack(tc, keep)
        if cm is not None:
            data["cm"] = cm[keep]
        with io.BytesIO() as buf:
            np.savez(buf, **data)
            frame = self.compress(buf.getbuffer())
        try:
            if self.file.write(frame) != len(frame):
                raise OSError(errno.ENOSPC, "Incomplete LD cache write")
        except OSError as exc:
            self._disk_error(exc)
            return
        self.lengths.append(len(frame))
        self.checksums.append(zlib.crc32(frame))
        self.stats["bytes"] += len(frame)
        self.stats["variants"] += len(data["ids"])

    def ready(self):
        # The annotation index grew while writing. Check again before
        # allocating K and Q, while a source replay is still possible.
        self.stats["used"] = self.file is not None and self.check_space()
        return self.stats["used"]

    def replay(self, samples, duos):
        self.file.seek(0)
        self.stats["replays"] += 1
        for length, checksum in zip(self.lengths, self.checksums, strict=True):
            frame = self.file.read(length)
            if len(frame) != length:
                raise ValueError("Truncated LD cache")
            if zlib.crc32(frame) != checksum:
                raise ValueError("Corrupt LD cache")
            # Each array is also CRC-checked by the NPZ reader. No pickled objects.
            with np.load(io.BytesIO(self.decompress(frame)), allow_pickle=False) as data:
                d = unpack_calls(data["d"], samples)
                tc = unpack_calls(data["tc"], duos) if "tc" in data else None
                yield (d, data["ids"], data["chrom"], data["nc"], data["freq"],
                       data["maf"], data.get("cm"), tc)
