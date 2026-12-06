"""Report Section 5.2, "Correctness".

1. The unmasked tower S-box equals the AES S-box for all 256 inputs.
2. The masked S-box gives D' + M' = S(s) for every input s, every input mask M and
   K independent sets of fresh masks (256 x 256 x 64 = 4,194,304 evaluations).
3. The scalar backend and the vectorised backend give identical outputs.
"""
import time
import numpy as np

try:
    from . import _path  # noqa: F401
except ImportError:
    import _path  # noqa: F401
import masked_sbox as ms

SBOX = np.array(ms.SBOX, np.uint8)


def fresh_masks(rng, n):
    """n independent sets of the six fresh masks r1..r6."""
    return {name: rng.integers(0, 1 << bits, n, dtype=np.uint8) for name, bits in ms.FRESH_MASKS.items()}


def check_unmasked_tower():
    failures = sum(ms.unmasked_tower_sbox(ms.Counter(), s) != ms.SBOX[s] for s in range(256))
    print(f"[5.2] Unmasked tower S-box vs AES S-box, 256 inputs: failures = {failures}")
    return failures


def check_masked_exhaustive(rng, K=64):
    t0 = time.time()
    s = np.repeat(np.arange(256, dtype=np.uint8), 256 * K)
    M = np.tile(np.repeat(np.arange(256, dtype=np.uint8), K), 256)
    Dp, Mp = ms.masked_sbox(ms.Vectorised(), s ^ M, M, fresh_masks(rng, len(s)))
    failures = int(np.sum((Dp ^ Mp) != SBOX[s]))
    print(f"[5.2] Masked S-box, every s x every M x {K} mask sets = {len(s):,} evaluations: "
          f"failures = {failures}  ({time.time() - t0:.1f}s)")
    return failures


def check_backends_agree(rng, n=20000, checked=2000):
    s = rng.integers(0, 256, n, dtype=np.uint8)
    M = rng.integers(0, 256, n, dtype=np.uint8)
    R = fresh_masks(rng, n)
    Dv, Mv = ms.masked_sbox(ms.Vectorised(), s ^ M, M, R)
    agree = all(ms.masked_sbox(ms.Counter(), int(s[i] ^ M[i]), int(M[i]), {k: int(v[i]) for k, v in R.items()})
                == (int(Dv[i]), int(Mv[i])) for i in range(checked))
    print(f"[5.2] Scalar and vectorised implementations agree on {checked:,} random cases: {agree}")
    return agree


if __name__ == "__main__":
    rng = np.random.default_rng(2026)
    check_unmasked_tower()
    check_masked_exhaustive(rng)
    check_backends_agree(rng)
