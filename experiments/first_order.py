"""Report Section 5.2, "First-order leakage", and Table 2.

For every intermediate value of the masked S-box (179 in total) we build its histogram
separately for each of the 256 secret inputs s (N evaluations each, fresh random M and
fresh masks), and test with a chi-square test of homogeneity whether the distribution
depends on s. Threshold: 0.01 / (number of intermediates)  (Bonferroni).

Two negative controls show that the test does detect leaks:
  unsafe      fresh mask added LAST in the masked product a_h * a_l  -> 3 values flagged
  zero_masks  all masks set to zero (no protection)                  -> 72 values flagged
"""
import time
import numpy as np
from scipy.stats import chi2, kstest

try:
    from . import _path  # noqa: F401
    from .correctness import fresh_masks
except ImportError:
    import _path  # noqa: F401
    from correctness import fresh_masks
import masked_sbox as ms


def p_values(rng, N, unsafe=False, zero_masks=False):
    """One p-value per intermediate value."""
    hists = None
    for s in range(256):
        if zero_masks:
            M = np.zeros(N, np.uint8)
            R = {k: np.zeros(N, np.uint8) for k in ms.FRESH_MASKS}
        else:
            M = rng.integers(0, 256, N, dtype=np.uint8)
            R = fresh_masks(rng, N)
        D = np.full(N, s, np.uint8) ^ M
        c = ms.Vectorised()
        c.record(D, 256)                      # the inputs D and M are intermediates too
        c.record(M, 256)
        ms.masked_sbox(c, D, M, R, unsafe)
        if hists is None:
            hists = [np.zeros((256, size), np.int64) for _, size in c.recorded]
        for h, (values, size) in zip(hists, c.recorded):
            h[s] = np.bincount(values.astype(np.int64), minlength=size)
    pvals = []
    for h in hists:
        h = h[:, h.sum(0) > 0]
        if h.shape[1] < 2:                    # constant value: cannot depend on s
            pvals.append(1.0)
            continue
        expected = h.sum(1, keepdims=True) * h.sum(0, keepdims=True) / h.sum()
        stat = ((h - expected) ** 2 / expected).sum()
        pvals.append(chi2.sf(stat, (h.shape[0] - 1) * (h.shape[1] - 1)))
    return np.array(pvals)


VARIANTS = (("masked S-box (order of Eq. (34))", {}),
            ("negative control: mask m_c added last in a_h*a_l", {"unsafe": True}),
            ("negative control: all masks zero", {"zero_masks": True}))


def run(rng, N=40000):
    results = {}
    for label, options in VARIANTS:
        t0 = time.time()
        p = p_values(rng, N, **options)
        flagged = int((p < 0.01 / len(p)).sum())
        print(f"[5.2] {label}: {len(p)} intermediates, N = {N:,} per input "
              f"({256 * N:,} evaluations), min p = {p.min():.3g}, flagged = {flagged}  ({time.time() - t0:.0f}s)")
        if not options:
            print(f"      Kolmogorov-Smirnov test that the p-values are uniform: p = {kstest(p, 'uniform').pvalue:.2f}")
        results[label] = (p, flagged)
    return results


if __name__ == "__main__":
    run(np.random.default_rng(2026))
