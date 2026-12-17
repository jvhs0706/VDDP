#!/usr/bin/env bash
#SBATCH --job-name=vdbm-baseline
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=128G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%N-%j.out
#SBATCH --error=logs/%N-%j.err

# VDBM baseline (baseline/vdbm, fixed harness) on the same node type and core count as our
# server benchmark (benchmark-slurm-by-2.sh: 64 CPUs). Exact binomial coin count, one secure
# coin toss per server (--morra seed), 2 servers, 2 clients, delta = 1e-10.
# Configurations above MAX_COINS coins per server are extrapolated from the calibrated per-coin
# cost measured with the same thread count (rows marked "extrapolated").
# Results are written under baseline/results/vdbm/ and are NOT committed automatically.

set -euo pipefail

PROJECT_ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
cd "$PROJECT_ROOT"
mkdir -p logs baseline/results/vdbm

if [[ -f "$HOME/.cargo/env" ]]; then
	. "$HOME/.cargo/env"
fi

THREADS="${SLURM_CPUS_PER_TASK:-64}"
REPEAT="${REPEAT:-5}"
MAX_COINS="${MAX_COINS:-10000000}"
TAG="vdbm-${SLURM_JOB_ID:-local}"
OUT="baseline/results/vdbm/${TAG}"
PLAN="python3 -I baseline/scripts/vdbm_plan.py"

(cd baseline/vdbm && cargo build --release --example vdbm_vddp_bench)

# Calibrate on a configuration large enough that thread start-up is negligible.
$PLAN calibrate --threads "$THREADS" --morra seed --nser 2 \
	--cal-d 256 --cal-nb 1024 --cal-clients 32 --cal "${OUT}-calibration.json"

for ((rep = 1; rep <= REPEAT; rep++)); do
	$PLAN run --threads "$THREADS" --morra seed --nser 2 --clients 2 --rule exact \
		--deltas 1e-10 --max-coins "$MAX_COINS" --cal "${OUT}-calibration.json" \
		> "${OUT}-rep${rep}.csv"
	echo "Completed VDBM repeat ${rep}/${REPEAT}: ${OUT}-rep${rep}.csv"
done
echo "VDBM baseline finished. Results: ${OUT}-*.csv"
