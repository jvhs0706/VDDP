#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
SERVER_LOG_FILE="${SERVER_LOG_FILE:-logs/benchmark-438196.csv}"
CLIENT_LOG_FILE="${CLIENT_LOG_FILE:-logs/client-protocol-benchmark-438197.csv}"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --log-file|--server-log)
      SERVER_LOG_FILE="$2"
      shift 2
      ;;
    --client-log)
      CLIENT_LOG_FILE="$2"
      shift 2
      ;;
    *)
      echo "Unknown argument: $1" >&2
      echo "Usage: plotting/run-all-plots.sh [--server-log <path>] [--client-log <path>]" >&2
      exit 1
      ;;
  esac
done

if command -v conda >/dev/null 2>&1; then
  # shellcheck disable=SC1091
  source "$(conda info --base)/etc/profile.d/conda.sh"
  conda activate vddp-plotting 2>/dev/null || true
fi

cd "$ROOT_DIR"
mkdir -p paper/figs

echo "[1/5] Generating theoretical circuit complexity plot..."
if [[ -f plotting/data/coins-grid-pow2.csv ]]; then
  python3 plotting/complexity-anal.py
else
  python3 plotting/complexity-anal.py --generate
fi
cp plotting/plots/complexity_comparison.pdf paper/figs/complexity_comparison.pdf

echo "[2/5] Generating emp-zk sampler comparison plot..."
python3 plotting/plot_emp_grid.py
cp plotting/plots/emp-grid.pdf paper/figs/emp_vs_noisette.pdf

echo "[3/5] Computing exact privacy-utility excess and table..."
python3 plotting/compute_utility.py
python3 plotting/make_utility_table.py

echo "[4/5] Converting protocol costs and generating server latency table..."
python3 plotting/to_protocol_costs.py --format vddlm-server \
  --input "$SERVER_LOG_FILE" --n-clients 2 \
  --output plotting/data/server-vddlm.csv
if compgen -G "baseline/results/vdbm/vdbm-437217-rep*.csv" >/dev/null; then
  python3 plotting/to_protocol_costs.py --format vdbm-server \
    --input baseline/results/vdbm/vdbm-437217-rep*.csv \
    --output plotting/data/server-vdbm.csv
fi
python3 plotting/make_server_table.py

echo "[5/5] Generating client protocol latency table..."
python3 plotting/make_client_table.py --input "$CLIENT_LOG_FILE"

echo "Regenerated two plots and three tables."
