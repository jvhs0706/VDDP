#!/usr/bin/env bash
#SBATCH --job-name=client-protocol-by-2
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=64
#SBATCH --mem=128G
#SBATCH --time=29-23:59:59
#SBATCH --output=logs/%N-%j.out
#SBATCH --error=logs/%N-%j.err

set -euo pipefail

PROJECT_ROOT="${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
cd "$PROJECT_ROOT"
mkdir -p logs

if [[ -f "$HOME/.cargo/env" ]]; then
	# Use the rustup toolchain if it is available in the job environment.
	. "$HOME/.cargo/env"
fi

BENCHMARK_RESULTS="${BENCHMARK_RESULTS:-logs/client-protocol-benchmark-${SLURM_JOB_ID:-local}.csv}"

if [[ -f "$BENCHMARK_RESULTS" ]]; then
	echo "Benchmark results file '$BENCHMARK_RESULTS' already exists. Please remove it before running the benchmark." >&2
	exit 1
fi

# shellcheck disable=SC2086  # N_SER is intentionally word-split
./benchmark-client-protocol.sh \
	--d 16 64 256 1024 4096 \
	--n-ser ${N_SER:-2 4 8} \
	--csv "$BENCHMARK_RESULTS" \
	--repeat 5 \
	--release

echo "Benchmark completed. Results saved to '$BENCHMARK_RESULTS'."
# Set AUTO_COMMIT=0 to leave results uncommitted (e.g., when running in a separate worktree).
if [[ "${AUTO_COMMIT:-1}" == 1 ]]; then
	git add "$BENCHMARK_RESULTS"
	git commit -m "Add client protocol benchmark results for job ${SLURM_JOB_ID:-local} on node ${SLURMD_NODENAME:-$(hostname)}"
	git push
fi
