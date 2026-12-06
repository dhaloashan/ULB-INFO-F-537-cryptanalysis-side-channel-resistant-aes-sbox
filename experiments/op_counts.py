"""Report Section 6.2: operation and gate counts (Tables 3 and 4).

Runs one S-box evaluation with the counting backend and prints how many field operations,
AND/XOR/NOT gates and random bits it used, for the unmasked and the masked tower S-box.
These numbers do not depend on the input or on the random masks.
"""
import numpy as np

try:
    from . import _path  # noqa: F401
except ImportError:
    import _path  # noqa: F401
import masked_sbox as ms


def run():
    rng = np.random.default_rng(0)
    cu = ms.Counter()
    ms.unmasked_tower_sbox(cu, 0x53)
    cm = ms.Counter()
    r = {k: cm.random(bits, rng) for k, bits in ms.FRESH_MASKS.items()}
    ms.masked_sbox(cm, 0x53 ^ 0xA7, 0xA7, r)

    rows = [("Multiplications in GF(2^4)", cu.ops["mul16"], cm.ops["mul16"]),
            ("Multiplications in GF(2^2), incl. inside GF(2^4)", cu.ops["mul4"], cm.ops["mul4"]),
            ("AND gates", cu.AND, cm.AND),
            ("XOR gates", cu.XOR, cm.XOR),
            ("NOT gates (constant 0x63)", cu.NOT, cm.NOT),
            ("Total gates", cu.AND + cu.XOR + cu.NOT, cm.AND + cm.XOR + cm.NOT),
            ("Fresh random bits", cu.rand, cm.rand)]
    print("[6.2] Table 4: cost of one S-box evaluation")
    print(f"      {'':50}{'unmasked':>10}{'masked':>10}{'ratio':>8}")
    for name, a, b in rows:
        ratio = f"{b / a:8.1f}" if a else f"{'':8}"
        print(f"      {name:50}{a:>10}{b:>10}{ratio}")

    ci = ms.Counter()
    ms.masked_inv256(ci, 0x12, 0x34, {k: 1 for k in ms.FRESH_MASKS})
    print(f"[6.2] Table 3, last row (GF(2^4) operations in one masked inversion): "
          f"Mult {ci.ops['mul16']}, MultConst {ci.ops['cp0']}, Square {ci.ops['sq16']}")
    print(f"      GF(2^2) operations in the masked inversion: Mult {ci.ops['mul4'] - 4 * ci.ops['mul16']}, "
          f"MultConst {ci.ops['cq0'] - ci.ops['mul16']}, Square {ci.ops['sq4']}")

    merged = [ms.apply_cols(ms.L_COLS, ms.apply_cols(ms.TINV_COLS, 1 << i)) for i in range(8)]
    print(f"[6.2] XOR cost of the linear maps: T {ms.xor_cost(ms.T_COLS, 8)}, T^-1 {ms.xor_cost(ms.TINV_COLS, 8)}, "
          f"L {ms.xor_cost(ms.L_COLS, 8)}, merged L*T^-1 {ms.xor_cost(merged, 8)}")
    q0 = ms.xor_cost(ms.lin_cols(lambda a: ms.mul4(a, ms.Q0), 2), 2)
    p0 = {hex(p): ms.xor_cost(ms.lin_cols(lambda a, p=p: ms.mul16(a, p), 4), 4) for p in range(8, 16)}
    print(f"[3.1] XOR cost of multiplying by q0 = 0x2: {q0}; by the admissible p0 values: {p0}")


if __name__ == "__main__":
    run()
