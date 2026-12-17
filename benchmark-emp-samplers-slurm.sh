#!/usr/bin/env bash
#SBATCH --job-name=emp-samplers
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%N-%j.out
#SBATCH --error=logs/%N-%j.err

# Same-backend comparison on emp-zk (QuickSilver): our VDDLM threshold-comparison circuit vs
# Noisette's cumulative-distribution lookup sampler (Pang et al., ePrint 2026/074), one server's
# discrete Laplace noise over d bins, delta = 1e-10. Both target Lap_Z(Delta/eps) with L1
# sensitivity Delta (SENS); our parameters are calibrated so that eps_hat <= eps. Both samplers
# share the same harness (baseline/scripts/bench_emp_samplers.py), setup, public-coin randomness,
# data commitment, add/reveal, and measurement. Results are NOT committed automatically.

set -euo pipefail

PROJECT_ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
cd "$PROJECT_ROOT"
mkdir -p logs

if [[ -f "$HOME/.cargo/env" ]]; then
	. "$HOME/.cargo/env"
fi

REPEAT="${REPEAT:-5}"
SENS="${SENS:-1}"
DIMS="${DIMS:-16 64 256 1024 4096 16384 65536 262144}"
EPSILONS="${EPSILONS:-3.125e-2 6.25e-2 1.25e-1 2.5e-1 5e-1 1 2 4}"
SAMPLERS="${SAMPLERS:-vddlm noisette}"
TAG="${TAG:-${SLURM_JOB_ID:-local}}"
THREADS="${EMP_THREADS:-1}"
JOB="${SLURM_JOB_ID:-local}"
# Distinct port range per job so concurrent jobs on one node do not collide.
if [[ "$JOB" =~ ^[0-9]+$ ]]; then
	PORT=$((20000 + (JOB % 300) * 100))
else
	PORT=20000
fi
WORKDIR="$(mktemp -d "${TMPDIR:-/tmp}/emp-samplers-${JOB}-XXXX")"

cargo build --release --bin select_params --bin evaluate_params
if [[ ! -x baseline/emp-samplers/build/bin/bench_vddlm || ! -x baseline/emp-samplers/build/bin/bench_dlap ]]; then
	JOBS="${SLURM_CPUS_PER_TASK:-8}" bash baseline/scripts/build_emp_samplers.sh
fi

OUTNAME="bench-${TAG}-sens${SENS}.jsonl"
for sampler in $SAMPLERS; do
	mkdir -p "baseline/results/${sampler}-emp"
	# shellcheck disable=SC2086  # DIMS / EPSILONS are intentionally word-split
	python3 -I baseline/scripts/bench_emp_samplers.py --sampler "$sampler" --sens "$SENS" \
		--d $DIMS --eps $EPSILONS --vddlm-calibrate cap --delta 1e-10 \
		--reps "$REPEAT" --threads "$THREADS" --port "$PORT" \
		--workdir "$WORKDIR" --out "baseline/results/${sampler}-emp/${OUTNAME}"
	PORT=$((PORT + 50))
done
rm -rf "$WORKDIR"
echo "emp sampler comparison finished: baseline/results/{${SAMPLERS// /,}}-emp/${OUTNAME}"
