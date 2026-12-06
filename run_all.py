"""Reproduce every number in report Sections 5 and 6 (Python part).

    python3 run_all.py            full run, exactly the numbers in the report (about 1 minute)
    python3 run_all.py --quick    10x fewer leakage samples, for a fast check (a few seconds)

The output is also saved to results/run_all_output.txt.
The C timing benchmark (Section 6.3) is separate: see c_benchmark/ or run `make bench`.
"""
import sys
import time
from contextlib import redirect_stdout
from pathlib import Path

import numpy as np

from experiments import correctness, first_order, op_counts

SEED = 2026   # fixed seed: the same seed and the same order of tests give the report's numbers


class Tee:
    def __init__(self, *streams): self.streams = streams
    def write(self, text): [s.write(text) for s in self.streams]
    def flush(self): [s.flush() for s in self.streams]


def main():
    quick = "--quick" in sys.argv
    out = Path(__file__).resolve().parent / "results" / ("run_all_output_quick.txt" if quick else "run_all_output.txt")
    out.parent.mkdir(exist_ok=True)
    with open(out, "w") as f, redirect_stdout(Tee(sys.stdout, f)):
        t0 = time.time()
        print("=== Section 5.2: correctness ===")
        rng = np.random.default_rng(SEED)
        correctness.check_unmasked_tower()
        correctness.check_masked_exhaustive(rng)
        correctness.check_backends_agree(rng)
        print("\n=== Section 5.2: first-order leakage (Table 2) ===")
        first_order.run(rng, N=4000 if quick else 40000)
        print("\n=== Section 6.2: operation counts (Tables 3 and 4) ===")
        op_counts.run()
        print(f"\nDone in {time.time() - t0:.0f}s. Output saved to {out.relative_to(out.parents[1])}")


if __name__ == "__main__":
    main()
