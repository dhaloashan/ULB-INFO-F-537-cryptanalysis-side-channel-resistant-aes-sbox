"""Constants of the tower field used in the report (Section 3.1, Table 1).

    GF(2^2) = GF(2)[u] / (u^2 + u + 1)
    GF(2^4) = GF(2^2)[y] / (y^2 + y + q0),   q0 = 0x2 (= u)
    GF(2^8) = GF(2^4)[x] / (x^2 + x + p0),   p0 = 0x8 (= u*y)

Bytes in the tower basis are written a_h a_l (a_h = high nibble). Linear maps on bytes
are stored as their 8 column images: column i is the image of the byte with only bit i set.
"""
Q0 = 0x2
P0 = 0x8

# Basis change AES -> tower (T) and tower -> AES (T^-1), report Section 3
T_COLS = [0x01, 0x45, 0x60, 0x6A, 0x53, 0x93, 0x5D, 0xC8]
TINV_COLS = [0x01, 0xBC, 0x5C, 0xB0, 0xF2, 0x5B, 0x5F, 0x6F]

# Linear part L of the AES affine map (FIPS 197): b_i = a_i + a_{i+4} + a_{i+5} + a_{i+6} + a_{i+7}
L_COLS = [sum(1 << i for i in range(8) if j in (i, (i + 4) % 8, (i + 5) % 8, (i + 6) % 8, (i + 7) % 8))
          for j in range(8)]
AFFINE_CONSTANT = 0x63
