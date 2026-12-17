# VDDP / VDDLM Artifact

This repository implements the **Verifiable Distributed Differential Privacy (VDDP)** client and server protocols and the **Verifiable Distributed Discrete Laplace Mechanism (VDDLM)** in Rust using `arkworks` and `legogroth16` (commit-and-prove Groth16 on BLS12-381). The server circuit proves that a committed noise vector $r$ is computed correctly from a Legendre-PRF bitstream derived from the private seed $\sigma + \phi$, with a public commitment $\psi = \text{Poseidon}(\sigma, \rho)$. The noisy output $y = \langle x\rangle + r$ is checked against the clients' homomorphic Pedersen commitments outside the circuit (see [Data Commitments](#data-commitments)).

Baseline comparisons (VDBM and `emp-zk` implementations of Noisette's lookup sampler and VDDLM) live under [`baseline/`](baseline/README.md); plotting and LaTeX table generators live under [`plotting/`](plotting/README.md).

## Overview

The project contains four main Rust binaries:

- `vddp`: runs the server protocol ($\Pi_{\mathrm{ser}}$), creates a proof, and verifies it
- `select_params`: selects quantized circuit parameters from target privacy inputs (Algorithm 2)
- `evaluate_params`: computes realized privacy metrics $(\hat{\epsilon}, \hat{\delta})$ from a parameter file (Theorem 4.1)
- `client-protocol`: secret-shares and commits a private one-hot vector, and proves it is one-hot ($\Pi_{\mathrm{cli}}$)

Benchmark and reproduction wrappers:

- `parameter_pipeline.sh`: select and evaluate one parameter set
- `benchmark_pipeline.sh`: run analysis-only or proof-backed server sweeps (with `--cap-epsilon` calibration)
- `benchmark-slurm.sh`, `benchmark-slurm-by-2.sh`, `benchmark-slurm-by-2-quick.sh`: SLURM server benchmark jobs
- `benchmark-client-protocol.sh`, `benchmark-client-protocol-slurm-by-2.sh`: client protocol benchmark sweeps
- `benchmark-vdbm-slurm.sh`, `benchmark-emp-samplers-slurm.sh`: SLURM jobs for VDBM and emp-zk/Noisette comparisons
- `plotting/run-all-plots.sh`: regenerate the two plots and three experimental tables in the paper and supplement

## Circuit Model

For each block $j = 0, \dots, d-1$ and level $i = 0, \dots, \gamma - 1$, the circuit consumes two groups of PRF bits:

- $b_{+,i,j,0:\nu_i-1}$
- $b_{-,i,j,0:\nu_i-1}$

where $\gamma = |\{\nu_i\}|$. The total PRF bits per block is

$$
2\sum_{i=0}^{\gamma-1} \nu_i
$$

Define

$$
V_{+,i,j} = \sum_{k=0}^{\nu_i-1} 2^k b_{+,i,j,k},
\qquad
V_{-,i,j} = \sum_{k=0}^{\nu_i-1} 2^k b_{-,i,j,k}
$$

and threshold responses

$$
r_{i,j} = \mathbf{1}[V_{+,i,j} < \tau_i] - \mathbf{1}[V_{-,i,j} < \tau_i]
$$

so each $r_{i,j} \in \{-1, 0, 1\}$. Threshold comparisons are evaluated directly on the boolean-constrained coin bits (one zero test on bits above $\mathrm{bitlen}(\tau_i)$ plus at most $\mathrm{bitlen}(\tau_i)-1$ products). The per-block random contribution is

$$
r_j = \sum_{i=0}^{\gamma-1} 2^i r_{i,j}
$$

The noise vector $(r_0, \dots, r_{d-1})$ is the committed witness of the LegoGroth16 proof (the
first $d$ witnesses allocated by the circuit). With the server's aggregated share
$\langle x\rangle_j = \sum_{n=0}^{N-1} \langle x_n\rangle_j$ received from the $N$ accepted
clients, the server publishes

$$
y_j = \langle x\rangle_j + r_j,
$$

which the verifier checks outside the circuit (see [Data Commitments](#data-commitments)). The
circuit therefore does not depend on $N$.

## Legendre PRF Relation

For stream index $k$ and quadratic non-residue $t = 7 \in \mathbb{F}_r$:

$$
x_k = (\sigma + \phi) + (k + 1),
\qquad
p_k = x_k b_k,
\qquad
w_k^2 = t x_k + (1 - t) p_k.
$$

With boolean-constrained $b_k \in \{0, 1\}$, each LPRF bit uses 3 R1CS constraints total (matching Eq. (3) of the paper).

## Public And Private Inputs

Public inputs verified by the circuit proof:

- $\phi$
- $\psi = \text{Poseidon}(\sigma, \rho)$

Public values checked outside the circuit: the output $\{y_j\}_{j=0}^{d-1}$ and the clients'
share commitments.

Private witnesses:

- $\sigma \in \mathbb{F}$: server seed
- $\rho \in \mathbb{F}$: seed commitment randomness
- PRF-derived bits and square-root witnesses
- noise vector $r \in \mathbb{F}^d$ (committed witness)

## Poseidon Commitment Constraint

The circuit enforces $\psi = \text{Poseidon}(\sigma, \rho)$ inside the R1CS using `PoseidonSpongeVar` and constrains equality with the public input $\psi$.

## Data Commitments

Clients, servers, and the verifier share one transparent Pedersen key
$[G_0, \dots, G_{d-1}, H]$ in $\mathbb{G}_1$ of BLS12-381, derived by hashing to the curve
(`src/lib.rs`). Its scalar field is the circuit field, so
$\mathrm{Com}(v; t) = \sum_k v_k G_k + tH$ is additively homomorphic over the secret shares.
The same key is the CP_link key of LegoGroth16, which proves that a commitment `link_d` under this
key opens to the circuit's committed witnesses.

Client protocol (`client-protocol`), for a one-hot vector $x \in \{0,1\}^d$:

1. The client samples $\rho$, additively shares $(x, \rho)$ among $n_{\mathrm{ser}}$ servers (sending 32-byte ChaCha20 seeds to $n_{\mathrm{ser}} - 1$ servers and an explicit share only to the last server), and publishes $\langle c\rangle_i = \mathrm{Com}(\langle x\rangle_i; \langle\rho\rangle_i)$.
2. Each server checks that its expanded/received share opens $\langle c\rangle_i$.
3. The client proves that the committed witness is one-hot, with CP_link blinding $\rho$, so
   `link_d` $= \mathrm{Com}(x; \rho) = \sum_i \langle c\rangle_i$.
4. The verifier recomputes $\sum_i \langle c\rangle_i$, checks it equals `link_d`, and verifies the proof.

Server protocol (`vddp`):

1. The server sums the accepted clients' shares $\langle x\rangle$ and blinding shares
   $\langle\rho\rangle$, and the verifier sums their commitments to $\langle c\rangle$.
2. The server publishes $y = \langle x\rangle + r$ and proves the noise with CP_link blinding
   $-\langle\rho\rangle$, so `link_d` $= \mathrm{Com}(r; -\langle\rho\rangle) = \mathrm{Com}(y; 0) - \langle c\rangle$.
3. The verifier checks `link_d` $= \mathrm{Com}(y; 0) - \langle c\rangle$ and verifies the proof.

## Parameter Selection (`select_params`)

Given design inputs $(\epsilon', \delta, \Delta, c)$ with tolerance $\xi = c \epsilon'$, define $\text{Logit}(p) = \ln \frac{p}{1-p}$ and $\text{Sigmoid}(t) = \frac{1}{1+e^{-t}}$. Along a prefix $(\hat{p}_0, \dots, \hat{p}_{i-1})$ with $S = \sum_{j=0}^{i-1} \text{Logit}(\hat{p}_j)$:

1. Adjusted target probability: $p_i^* = \text{Sigmoid}\!\left(S - \frac{\epsilon'}{\Delta}\right)$.
2. Realized step cost: $a_i(p) = -\text{Logit}(p) + S$.
3. Minimal precision $\nu_i^{\min}$ is the smallest $\nu \ge 1$ whose nearest quantization $\lfloor 2^\nu p_i^* \rceil / 2^\nu$ satisfies $|a_i(\hat{p}_i) - \epsilon'/\Delta| \le c\epsilon'/\Delta$.
4. Branch-and-bound search (`select_params`, Algorithm 2) explores tolerant floor/ceil quantizations above $\nu_i^{\min}$ (up to 3 extra bits on continuing steps within the termination window and up to 32 extra bits on terminating steps) and returns a sequence minimizing $\sum_{i=0}^{\gamma-1} \nu_i$ subject to the tail bound $\prod_{j=\lceil \log_2 \Delta \rceil}^{\gamma-1} \hat{p}_j \le \delta$. (`--no-search` keeps only terminating-level lookahead; `--no-lookahead` uses greedy nearest rounding at every step.)

Practical limits: $\nu_i \le 250$, $\gamma \le 128$, $\tau_i \in [1, \min(2^{\nu_i}-1, 2^{64}-1)]$.

When `--cap-epsilon` is passed to `benchmark_pipeline.sh` (or `--vddlm-calibrate cap` in `baseline/scripts/bench_emp_samplers.py`), design budgets $\epsilon' \in [0.9\epsilon, \epsilon]$ (steps of $\times 0.995$) are scanned and the cheapest parameter set with $\hat{\epsilon} \le \epsilon$ and $\hat{\delta} \le \delta$ is selected.

## Parameter Evaluation (`evaluate_params`)

Given selected quantized parameters $(\nu_i, \tau_i)$, reconstruct $\hat{p}_i = 2^{-\nu_i} \tau_i$ and $\hat{a}_i = -\text{Logit}(\hat{p}_i) + \sum_{j=0}^{i-1} \text{Logit}(\hat{p}_j)$, reporting:

$$
\hat{\epsilon} = \Delta \cdot \max_{i=0}^{\gamma-1} \hat{a}_i,
\qquad
\hat{\delta} = \prod_{i=\lceil \log_2 \Delta \rceil}^{\gamma-1} \hat{p}_i,
\qquad
\text{coins per dim} = 2\sum_{i=0}^{\gamma-1} \nu_i.
$$

## CLI Usage

```bash
cargo build --release

# Server protocol on one parameter file
cargo run --release --bin vddp -- --params params/example_params.toml

# Select and evaluate parameters
bash parameter_pipeline.sh 1.0 1e-10 0.05 1 256 4

# Client protocol
cargo run --release --bin client-protocol -- --d 256 --n-ser 2

# Client benchmark sweep
./benchmark-client-protocol.sh --d 16 64 256 1024 4096 --n-ser 2 4 8 --repeat 5 --csv client-protocol.csv --release

# Server benchmark sweep (calibrated so eps_hat <= eps)
./benchmark_pipeline.sh \
  --epsilon 3.125e-2 6.25e-2 1.25e-1 2.5e-1 5e-1 1 2 4 \
  --delta 1e-10 --c 0.05 --sensitivity 1 \
  --n 2 --d 16 64 256 1024 4096 \
  --repeat 5 --cap-epsilon --release --csv benchmark.csv
```

### CSV Headers

Client benchmark (`benchmark-client-protocol.sh`):

```text
dimension,n-ser,repeat,constraints-count,setup-time-ms,share-commit-time-ms,proving-time-ms,server-share-check-time-ms,verifying-time-ms,output-size-kb,server-messages-size-kb,proof-size-kb,upload-size-kb,latency-lan-ms,latency-wifi-ms,latency-mobile-ms,latency-constrained-mobile-ms
```

Server benchmark (`benchmark_pipeline.sh`):

```text
number-of-clients-n,number-of-bins-d,ideal-epsilon,ideal-delta,parameter-generation-sensitivity,parameter-generation-c,ideal-expected-absolute-error,ideal-expected-squared-error,real-epsilon,real-delta,coins-per-dim,actual-average-absolute-error,actual-average-squared-error,constraints-count,setup-time-ms,proving-time-ms,output-size-kb,proof-size-kb,verifying-time-ms,latency-lan-ms,latency-wifi-ms,design-epsilon
```

Analysis-only (`benchmark_pipeline.sh --analysis-only`):

```text
number-of-clients-n,number-of-bins-d,ideal-epsilon,ideal-delta,parameter-generation-sensitivity,parameter-generation-c,ideal-expected-absolute-error,ideal-expected-squared-error,real-epsilon,real-delta,coins-per-dim,design-epsilon
```

### Network Profiles (`plotting/figure_style.py`)

| Profile | RTT | Uplink bandwidth |
|---|---:|---:|
| LAN | 1 ms | 1 Gbit/s |
| WAN | 20 ms | 20 Mbit/s |
| Mobile | 50 ms | 10 Mbit/s |
| Constrained mobile | 100 ms | 1 Mbit/s |

For unified protocol-cost conversion (`plotting/to_protocol_costs.py`), both VDDLM and VDBM server protocols are charged 3 one-way message flights (`3 * RTT / 2`) plus serialization delay (`8 * upload_bytes / bandwidth`); client submissions are non-interactive (`1 * RTT / 2`).

