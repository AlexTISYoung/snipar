"""Two-bit hard calls shared by sibling IBD and GRDR temporary storage."""
from numba import njit, prange
import numpy as np


@njit(cache=True, parallel=True)
def pack_calls(values, out):
    for row in prange(values.shape[0]):
        for byte in range(out.shape[1]):
            word = 0
            for shift in range(min(4, values.shape[1] - 4 * byte)):
                call = values[row, 4 * byte + shift]
                code = int(call) if np.isfinite(call) and call >= 0 else 3
                word |= code << (2 * shift)
            out[row, byte] = word


@njit(cache=True)
def unpack_calls(packed, width):
    """Restore marker rows in order. Code 3 represents a missing call."""
    if packed.shape[1] != (width + 3) // 4:
        raise ValueError("Inconsistent number of packed genotype columns")
    result = np.empty((len(packed), width), dtype=np.int8)
    for row in range(len(packed)):
        for col in range(width):
            value = (packed[row, col // 4] >> (2 * (col % 4))) & 3
            result[row, col] = -1 if value == 3 else value
    return result
