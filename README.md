# Masked AES S-box (tower field): code for report Sections 5 and 6

INFO-F-537 Cryptanalysis (ULB), project topic 4.1: *Side-channel resistant implementation of the AES S-box*.

This code implements the AES S-box with the inversion computed in the tower field
GF(((2^2)^2)^2), masks it with first-order Boolean masking as in Oswald, Mangard,
Pramstaller and Rijmen (FSE 2005), tests it, and measures its cost.
Every number in Sections 5 and 6 of the report comes from these scripts.

## Folder structure

```
masked_aes_sbox/
├── README.md
├── Makefile                  shortcuts: make install / quick / test / counts / bench
├── requirements.txt          numpy, scipy
├── run_all.py                runs every Python experiment and saves the output
├── masked_sbox/              the S-box itself (Python package)
│   ├── constants.py          q0, p0, matrices T, T^-1, L            (report Section 3)
│   ├── field.py              GF(2^2), GF(2^4), AES-field arithmetic, reference S-box
│   ├── backends.py           Counter (counts gates) and Vectorised (NumPy, records values)
│   └── sbox.py               masked product, masked inversion, masked S-box (Section 4)
├── experiments/
│   ├── correctness.py        Section 5.2, correctness
│   ├── first_order.py        Section 5.2, first-order leakage test (Table 2)
│   └── op_counts.py          Section 6.2, operation and gate counts (Tables 3 and 4)
├── c_benchmark/
│   ├── masked_sbox_bench.c   Section 6.3, timing in C (Table 5)
│   ├── tables.h              constants for C (generated, do not edit)
│   └── gen_tables.py         regenerates tables.h from masked_sbox/constants.py
└── results/
    ├── run_all_output.txt    output of `python3 run_all.py`
    └── bench_output.txt      output of `make bench`
```

## Which file produces which part of the report

| Report | What | File | Command |
|---|---|---|---|
| 5.1 | The design | `masked_sbox/` | (library, used by everything) |
| 5.2 Correctness | 4,194,304 evaluations, 0 failures | `experiments/correctness.py` | `make test` |
| 5.2 First-order leakage, Table 2 | 179 intermediates, 0 / 3 / 72 flagged | `experiments/first_order.py` | `make test` |
| 6.2 Tables 3 and 4 | 12 / 2 / 4; 240 AND, 560 XOR, 18 random bits | `experiments/op_counts.py` | `make counts` |
| 6.3 Table 5 | time per S-box in C | `c_benchmark/masked_sbox_bench.c` | `make bench` |

## Setup (Kali Linux)

Kali blocks `pip install` outside a virtual environment, so use one of these:

```bash
# Option A: system packages
sudo apt install python3-numpy python3-scipy build-essential

# Option B: virtual environment inside this folder
sudo apt install python3-venv build-essential
make install
```

## Running

```bash
make quick     # fast check, a few seconds
make test      # full Python run: exactly the numbers in the report (about 30-60 s)
make counts    # only the operation counts
make bench     # compile and run the C timing benchmark
```

Without `make`: `python3 run_all.py`, `python3 run_all.py --quick`,
`python3 experiments/op_counts.py`, and for C:
`gcc -O2 -march=native -o c_benchmark/bench c_benchmark/masked_sbox_bench.c && ./c_benchmark/bench`.

## Expected output (`make test`)

```
[5.2] Unmasked tower S-box vs AES S-box, 256 inputs: failures = 0
[5.2] Masked S-box, every s x every M x 64 mask sets = 4,194,304 evaluations: failures = 0
[5.2] Scalar and vectorised implementations agree on 2,000 random cases: True
[5.2] masked S-box (order of Eq. (34)): 179 intermediates ... min p = 0.00262, flagged = 0
      Kolmogorov-Smirnov test that the p-values are uniform: p = 0.87
[5.2] negative control: mask m_c added last in a_h*a_l: ... flagged = 3
[5.2] negative control: all masks zero: ... flagged = 72
[6.2] Table 4: ... AND 60 -> 240, XOR 178 -> 560, total 242 -> 804 (3.3x), 18 random bits
[6.2] Table 3, last row: Mult 12, MultConst 2, Square 4
```

## Notes

- **Reproducibility.** `run_all.py` uses the fixed seed 2026 and runs the tests in a fixed order,
  which gives exactly the report's numbers. Running `experiments/first_order.py` on its own uses
  the same seed but a different order, so its p-values differ slightly (the conclusion does not).
  The operation counts never change.
- **Timings depend on the machine.** Report Table 5 was measured on an Intel Xeon at 2.8 GHz
  (table 2.5 ns, unmasked tower 64.7 ns, masked tower 215.0 ns). On another machine expect
  different values, and a different masked/unmasked ratio. `results/bench_output.txt` is from
  an Intel Xeon at 2.1 GHz.
- **The masks.** The six fresh masks are called r1 to r6 as in report Figure 1:
  r1, r2, r3 in GF(2^4) and r4, r5, r6 in GF(2^2), 18 bits per S-box.
- **Design choice.** Every operation goes through a "backend" object. The same S-box code
  therefore runs once with `Counter` (to count gates) and once with `Vectorised` (to test
  millions of inputs and record all 179 intermediate values).
- The C benchmark uses a fast non-cryptographic random generator; a real device needs a true RNG.
