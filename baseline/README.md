# Baselines

Third-party baseline implementations used in the experiments, with our modifications, benchmark
drivers, and results. Keep this file up to date whenever a baseline or its harness changes.

```text
baseline/
  vdbm/          VDBM baseline (upstream + build/threat-model fixes + benchmark harness)
  emp-samplers/  emp-zk (QuickSilver) implementations of Noisette's CDF-lookup sampler and VDDLM
  scripts/       benchmark drivers and parameter tools
  results/       calibration files, measured grids, and logs
```

## VDBM (Biswas and Cormode, CCS 2023)

- Paper: "Interactive Proofs for Differentially Private Counting", CCS 2023; arXiv 2208.09011.
- Upstream: https://github.com/abiswas3/Verifiable-Differential-Privacy, commit `29b226f`
  (the anonymous artifact linked from the paper has expired). License: MIT (`vdbm/LICENSE`).
- The upstream code is a set of single-threaded micro-benchmarks (Pedersen commitments on
  Ristretto, sigma OR-proofs per noise coin, Morra coin tossing), not an end-to-end protocol.

### Our modifications

1. Build compatibility fixes on `Cargo.toml` and `benches/ccs_benchmarks.rs`:
   - `Cargo.toml`: pin `bulletproofs = "4"` (version 5 breaks the unrelated `range_proof` example).
   - `benches/ccs_benchmarks.rs`: fix two compile errors against the upstream library.
   - `vdbm/Cargo.lock` is added. Upstream uses `"*"` dependencies, so the lockfile pins the
     versions we benchmark (curve25519-dalek 3.2.1, u64 serial backend).
2. New harness `vdbm/examples/vdbm_vddp_bench.rs` (ours). It runs the full per-server and per-client
   protocol with the upstream `create_proof_*` and `Board::verify`, and adds the fixes needed
   for a sound comparison under our threat model:
   - servers check that client shares open the published share commitments;
   - proofs are verified against the published statements (commitments) explicitly;
   - the client proves a one-hot vector (bit proofs per entry plus a sum check);
   - public coins are generated after the server's coin commitments, either per coin with Morra
     as in the paper (`--morra percoin`) or by one coin toss expanded with a PRG (`--morra seed`).

### Security gaps found in upstream (not fixed in the library itself)

- Public coins: `examples/full_worked_out_example.rs:57` lets the server choose the "public"
  coins; `examples/morra.rs` never checks openings. A malicious server could cancel its noise.
- Fiat-Shamir hashes only `(com, d0, d1)` (no domain separation or context), and verification
  uses `assert_eq!` (a bad proof crashes the verifier instead of being rejected).
- `Client::send_input_to_sever` never proves anything.
- `fhhann/RobustVerifiableDP` (a follow-up) drops the bit proofs on server noise coins, so it is
  not used as a baseline.

### Coin count

Number of fair coins per dimension and server for (epsilon, delta), sensitivity 1:

- VDBM paper (Lemma 2.1): `n_b = ceil(100 ln(2/delta) / eps^2)` (proof valid for eps <= 1);
- exact minimum for the binomial mechanism (`--rule exact`, default): `scripts/binomial_exact.py`.

All end-to-end experiments against VDBM use `--rule exact` and `--morra seed`.

### Running

```bash
cd baseline/vdbm && cargo build --release --example vdbm_vddp_bench
cd ../scripts
python3 -I vdbm_plan.py calibrate            # measure per-coin costs on this node
python3 -I vdbm_plan.py plan                 # print the grid (measured vs extrapolated)
python3 -I vdbm_plan.py run --morra seed     # run feasible configs, extrapolate the rest
```

Configurations with more than `--max-coins` coins per server (default 2e5; `1e7` in
`benchmark-vdbm-slurm.sh`) are extrapolated from the calibrated per-coin costs (all costs are
linear in the number of coins); such rows have `mode=extrapolated`. Calibrate on an idle
benchmark node (the same node type as our runs), not on a shared login node.

## Same-Backend Sampler Comparison on `emp-zk` (Pang et al., IACR ePrint 2026/074)

- Paper: "Noisette: Certifying Differential Privacy Mechanisms Efficiently", IACR ePrint 2026/074.
- Backend: pinned `emp-toolkit` (`emp-tool` `11093a7`, `emp-ot` `52b32c8`, `emp-zk` `73ab193`),
  installed into a local prefix without `sudo` via `scripts/build_emp_samplers.sh`.
- Implementations (`emp-samplers/`):
  - `bench_dlap.cpp` + `cdf_lookup_sampler.h`: Noisette's cumulative-distribution lookup sampler
    with QuickSilver polynomial-product multiset verification and per-sample range checks, plus
    public-coin seed addition (`pi_rand`) required by our distributed threat model.
  - `bench_vddlm.cpp`: our VDDLM threshold-comparison sampling circuit (Algorithm 1) ported onto
    the exact same `emp-zk` backend, public-coin randomness, data commitment, addition, reveal,
    and measurement harness.
  - `scripts/dlap_table.py`: 120-digit `Decimal` CDF table generator following Table 1, Lemmas 1--2,
    and Fig. 17 of Pang et al.

### Security properties of the `emp-zk` comparison

Both samplers (`baseline/results/{noisette,vddlm}-emp/`) satisfy:

- **Unbiased distributed randomness:** Data `x` is committed first; the prover commits private bits
  `r_P` and flushes before the verifier samples and sends its fresh seed `s`; coins are evaluated
  as `r_P XOR PRG(s)`. The noise is a deterministic function of those coins (via threshold
  comparisons in `bench_vddlm` and via authenticated table lookup + partitioning range checks in
  `bench_dlap`).
- **Zero-knowledge view:** Commitments are masked by VOLE correlations, AND gates and lookup
  product checks use QuickSilver, and only `y = x + noise`, the range-check bit (`1` for an honest
  prover), and the zero-difference MAC `M_f XOR M_g` are opened.
- **Out of scope:** selective abort after seeing `s`, which affects both samplers equally and is
  discussed in Section VI of the paper.

Adversarial-prover tests (`scripts/attack_test_vddlm.py`, test-only `VDDP_ATTACK` hooks in
`bench_vddlm.cpp`):

| Prover behaviour | Verdict |
|---|---|
| Fixed coins (`r_P = 0`) | ACCEPT, and the noise remains unbiased across runs |
| Coins forced to 1 after seeing `s` (zero noise) | REJECT |
| Tampered output | REJECT |

### Running

```bash
bash baseline/scripts/build_emp_samplers.sh
python3 -I baseline/scripts/bench_emp_samplers.py --sampler noisette
python3 -I baseline/scripts/bench_emp_samplers.py --sampler vddlm --vddlm-calibrate cap
python3 -I baseline/scripts/summarize_emp_samplers.py baseline/results/noisette-emp/bench-437220.jsonl --out noisette.csv
```
