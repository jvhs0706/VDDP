# Plotting and Table Generation Guide

This directory contains the plotting, privacy-accounting verification, and LaTeX table generation scripts for the VDDP/VDDLM paper.

## Environment

```bash
conda env create -f plotting/env.yaml
conda activate vddp-plotting
```

Shared constants (the canonical privacy grid `EPSILONS = (1/32, ..., 4)`, network profiles `PROFILES`, and Matplotlib publication styling) live in `plotting/figure_style.py`.

## Regenerate the paper's plots and experimental tables

The script generates Figure 2 (`paper/figs/emp_vs_noisette.pdf`), Figure S3 (`paper/figs/complexity_comparison.pdf`), and the server, client, and utility tables. Figure 1 (`paper/figs/setting-new.pdf`) is maintained externally.

```bash
./plotting/run-all-plots.sh
```

Options:
- `--server-log <path>`: server benchmark CSV (default: `logs/benchmark-438196.csv`)
- `--client-log <path>`: client benchmark CSV (default: `logs/client-protocol-benchmark-438197.csv`)

## Scripts

### 1. Theoretical Coin Complexity (`plotting/complexity-anal.py`)
Compares fair coins per output dimension of VDDLM (`select_params` calibrated with `--cap-epsilon`) against Wei et al.'s statistical-distance-based construction (SDBC, CCS 2023) across $\Delta \in \{1, 10, 100\}$ and $\delta = 2^{-\kappa}$ ($\kappa \in \{64, 128, 192, 256\}$).

```bash
python3 plotting/complexity-anal.py                          # uses plotting/data/coins-grid-pow2.csv
python3 plotting/complexity-anal.py --generate               # recomputes the CSV first
python3 plotting/check_params_exact.py plotting/data/coins-grid-pow2.csv  # 100-digit exact verification
```

### 2. Same-Backend Sampling Circuit Comparison (`plotting/plot_emp_grid.py`, `plotting/make_emp_table.py`)
Compares our VDDLM circuit (`baseline/emp-samplers/bench_vddlm.cpp`) against Noisette's cumulative-distribution lookup sampler (`baseline/emp-samplers/bench_dlap.cpp`) on the `emp-zk` (QuickSilver) backend across $\Delta \in \{1, 10, 100\}$ and $d \in \{2^4, \dots, 2^{18}\}$ at $\delta = 10^{-10}$.

```bash
python3 plotting/plot_emp_grid.py -o paper/figs/emp_vs_noisette.pdf
python3 plotting/make_emp_table.py  # optional tabular version of the comparison
```

### 3. End-to-End Server & Client Tables (`plotting/to_protocol_costs.py`, `plotting/make_server_table.py`, `plotting/make_client_table.py`)
Normalizes raw benchmark CSVs into the unified cost schema (`figure_style.COST_COLUMNS`) and writes the LaTeX latency tables.

```bash
python3 plotting/to_protocol_costs.py --format vddlm-server \
  -i logs/benchmark-438196.csv --n-clients 2 -o plotting/data/server-vddlm.csv
python3 plotting/to_protocol_costs.py --format vdbm-server \
  -i baseline/results/vdbm/vdbm-437217-rep*.csv -o plotting/data/server-vdbm.csv
python3 plotting/make_server_table.py -o paper/tables/server_vs_vdbm.tex
python3 plotting/make_client_table.py -i logs/client-protocol-benchmark-438197.csv -o paper/tables/client.tex
```

### 4. Exact Privacy–Utility Trade-off (`plotting/compute_utility.py`, `plotting/make_utility_table.py`)
For aggregate noise $Z$ from $n_{\mathrm{ser}} \in \{4, 16, 64, 256\}$ servers, computes $L_1 = \mathbb{E}[|Z|]$ by FFT convolution and $L_2 = \sqrt{\mathbb{E}[Z^2]}$ by adding the server variances. Reports the percentage excess of each error over that of the sum of $n_{\mathrm{ser}}$ independent $\mathrm{Lap}_{\mathbb{Z}}(1/\hat{\epsilon})$ samples.

```bash
python3 plotting/compute_utility.py
python3 plotting/make_utility_table.py -o paper/tables/utility.tex
```
