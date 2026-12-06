"""Two "backends" that run the same S-box code in sbox.py.

Every operation of the S-box goes through a backend object `c` (c.mul4, c.add, ...).
That lets one implementation serve two purposes:

Counter     scalar values; counts every field operation, every AND/XOR/NOT gate and every
            random bit. Used for the efficiency estimate (report Section 6.2).
Vectorised  NumPy arrays (millions of evaluations at once); records every intermediate value.
            Used for the correctness and first-order leakage tests (report Section 5.2).
"""
import numpy as np

from .constants import Q0, P0, T_COLS, TINV_COLS, L_COLS, AFFINE_CONSTANT
from .field import (mul4, mul16, apply_cols, xor_cost,
                    SQ4_COLS, CQ0_COLS, SQ16_COLS, CP0_COLS)

LINEAR_MAPS = {"T": T_COLS, "Tinv": TINV_COLS, "L": L_COLS}


class Counter:
    """Scalar backend that counts operations and gates."""

    def __init__(self):
        self.ops = {}
        self.AND = self.XOR = self.NOT = self.rand = 0

    def _count(self, key):
        self.ops[key] = self.ops.get(key, 0) + 1

    def random(self, bits, rng):
        self.rand += bits
        return int(rng.integers(0, 1 << bits))

    def add(self, a, b, width):          # width = bits per element (2, 4 or 8)
        self._count(f"add{width}b"); self.XOR += width
        return a ^ b

    def mul4(self, a, b):
        self._count("mul4"); self.AND += 4; self.XOR += 3
        return mul4(a, b)

    def sq4(self, a):
        self._count("sq4"); self.XOR += xor_cost(SQ4_COLS, 2)
        return mul4(a, a)

    def cq0(self, a):
        self._count("cq0"); self.XOR += xor_cost(CQ0_COLS, 2)
        return mul4(a, Q0)

    def sq16(self, a):
        self._count("sq16"); self.XOR += xor_cost(SQ16_COLS, 4)
        return mul16(a, a)

    def cp0(self, a):
        self._count("cp0"); self.XOR += xor_cost(CP0_COLS, 4)
        return mul16(a, P0)

    def mul16(self, a, b):
        """GF(2^4) product from four GF(2^2) products, as in report Eq. (7)."""
        self._count("mul16")
        ah, al, bh, bl = a >> 2, a & 3, b >> 2, b & 3
        hh = self.mul4(ah, bh)
        hi = self.add(self.add(hh, self.mul4(ah, bl), 2), self.mul4(al, bh), 2)
        lo = self.add(self.mul4(al, bl), self.cq0(hh), 2)
        return (hi << 2) | lo

    def linear8(self, name, a):
        self._count(name); self.XOR += xor_cost(LINEAR_MAPS[name], 8)
        return apply_cols(LINEAR_MAPS[name], a)

    def add_constant(self, a):
        self.NOT += bin(AFFINE_CONSTANT).count("1")
        return a ^ AFFINE_CONSTANT


class Vectorised:
    """NumPy backend; every computed value is appended to self.recorded as (array, alphabet size)."""

    def __init__(self):
        self.recorded = []
        self.M4 = np.array([[mul4(a, b) for b in range(4)] for a in range(4)], np.uint8)
        self.M16 = np.array([[mul16(a, b) for b in range(16)] for a in range(16)], np.uint8)
        self.tables = {n: np.array([apply_cols(cols, a) for a in range(256)], np.uint8)
                       for n, cols in LINEAR_MAPS.items()}

    def record(self, value, size):
        self.recorded.append((value, size))
        return value

    def add(self, a, b, width):
        return self.record(a ^ b, 1 << width)

    def mul4(self, a, b):
        return self.record(self.M4[a, b], 4)

    def sq4(self, a):
        return self.record(self.M4[a, a], 4)

    def cq0(self, a):
        return self.record(self.M4[a, Q0], 4)

    def sq16(self, a):
        return self.record(self.M16[a, a], 16)

    def cp0(self, a):
        return self.record(self.M16[a, P0], 16)

    def mul16(self, a, b):
        ah, al, bh, bl = a >> 2, a & 3, b >> 2, b & 3
        hh = self.mul4(ah, bh)
        hi = self.add(self.add(hh, self.mul4(ah, bl), 2), self.mul4(al, bh), 2)
        lo = self.add(self.mul4(al, bl), self.cq0(hh), 2)
        return self.record((hi << 2) | lo, 16)

    def linear8(self, name, a):
        return self.record(self.tables[name][a], 256)

    def add_constant(self, a):
        return self.record(a ^ AFFINE_CONSTANT, 256)
