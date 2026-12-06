"""Masked AES S-box built on the tower field GF(((2^2)^2)^2).

Package layout
    constants.py  tower constants q0, p0 and the 8x8 matrices T, T^-1, L   (report Section 3)
    field.py      plain arithmetic in GF(2^2), GF(2^4) and the AES field  (report Section 3)
    backends.py   two ways to run the same S-box code: counting or vectorised
    sbox.py       masked product, masked inversion, masked S-box          (report Section 4)
"""
from .constants import Q0, P0, T_COLS, TINV_COLS, L_COLS
from .field import SBOX, mul4, mul16, apply_cols, lin_cols, xor_cost
from .backends import Counter, Vectorised
from .sbox import FRESH_MASKS, masked_mul, masked_inv16, masked_inv256, masked_sbox, unmasked_tower_sbox
