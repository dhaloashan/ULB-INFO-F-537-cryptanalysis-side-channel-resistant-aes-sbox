"""Plain (unmasked) arithmetic and helpers.

mul4 / mul16 : multiplication in GF(2^2) and GF(2^4) of the tower (report Eq. (7) applied
               one level down for GF(2^4)).
aes_mul/inv  : arithmetic in the AES field GF(2)[t]/(t^8+t^4+t^3+t+1), used only to build
               the reference S-box SBOX that everything is checked against.
"""
from .constants import Q0, P0, L_COLS, AFFINE_CONSTANT


def mul4(a, b):
    """GF(2^2): (a1 u + a0)(b1 u + b0) = (a1b1 + a1b0 + a0b1) u + (a1b1 + a0b0).  4 AND, 3 XOR."""
    a1, a0, b1, b0 = a >> 1, a & 1, b >> 1, b & 1
    t = a1 & b1
    return ((t ^ (a1 & b0) ^ (a0 & b1)) << 1) | (t ^ (a0 & b0))


def mul16(a, b):
    """GF(2^4) over GF(2^2): (a_h y + a_l)(b_h y + b_l) with y^2 = y + q0."""
    ah, al, bh, bl = a >> 2, a & 3, b >> 2, b & 3
    hh = mul4(ah, bh)
    return ((hh ^ mul4(ah, bl) ^ mul4(al, bh)) << 2) | (mul4(al, bl) ^ mul4(hh, Q0))


def apply_cols(cols, a):
    """Apply a linear map over GF(2), given by its column images, to the integer a."""
    r = 0
    for i, c in enumerate(cols):
        if (a >> i) & 1:
            r ^= c
    return r


def lin_cols(fn, bits):
    """Column images of a linear function fn on `bits`-bit values."""
    return [fn(1 << i) for i in range(bits)]


def xor_cost(cols, bits):
    """XOR gates of a fixed linear map: for each output bit, (number of ones in its row) - 1.
    Same convention as report Section 3.1 (e.g. multiplication by p0 = 0x8 costs 5)."""
    return sum(max(sum((c >> r) & 1 for c in cols) - 1, 0) for r in range(bits))


def aes_mul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        if a & 0x100:
            a ^= 0x11B
        b >>= 1
    return r


def aes_inv(a):
    return 0 if a == 0 else next(b for b in range(256) if aes_mul(a, b) == 1)


# Reference AES S-box, S(x) = L(x^-1) + 0x63, computed from the definition (FIPS 197)
SBOX = [apply_cols(L_COLS, aes_inv(x)) ^ AFFINE_CONSTANT for x in range(256)]
assert SBOX[0x00] == 0x63 and SBOX[0x53] == 0xED and SBOX[0xFF] == 0x16

# Fixed linear maps inside the tower (squarings and multiplications by the constants)
SQ4_COLS = lin_cols(lambda a: mul4(a, a), 2)
CQ0_COLS = lin_cols(lambda a: mul4(a, Q0), 2)
SQ16_COLS = lin_cols(lambda a: mul16(a, a), 4)
CP0_COLS = lin_cols(lambda a: mul16(a, P0), 4)
