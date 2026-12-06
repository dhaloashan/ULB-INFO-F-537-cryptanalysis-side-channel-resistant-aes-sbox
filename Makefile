# Masked AES S-box: reproduce the results of report Sections 5 and 6.
#   make install   create a virtual environment with numpy and scipy (needed once)
#   make all       Python experiments + C benchmark
#   make quick     fast check (fewer leakage samples)
#   make test      Section 5.2 correctness and leakage tests
#   make counts    Section 6.2 operation counts
#   make bench     Section 6.3 C timing
PY ?= $(if $(wildcard .venv/bin/python3),.venv/bin/python3,python3)
CC ?= gcc

.PHONY: install all quick test counts bench tables clean
all: test bench

install:
	python3 -m venv .venv && .venv/bin/pip install -r requirements.txt

quick:
	$(PY) run_all.py --quick

test:
	$(PY) run_all.py

counts:
	$(PY) experiments/op_counts.py

tables:
	$(PY) c_benchmark/gen_tables.py > c_benchmark/tables.h

c_benchmark/bench: c_benchmark/masked_sbox_bench.c c_benchmark/tables.h
	$(CC) -O2 -march=native -o $@ $<

bench: c_benchmark/bench
	./c_benchmark/bench | tee results/bench_output.txt

clean:
	rm -f c_benchmark/bench
	rm -rf __pycache__ */__pycache__
