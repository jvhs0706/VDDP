#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 6 ]]; then
  echo "Usage: $0 <epsilon> <delta> <c> <sensitivity> <d> <n>" >&2
  exit 1
fi

EPSILON="$1"
DELTA="$2"
C="$3"
SENSITIVITY="$4"
D="$5"
N="$6"

TMP_PARAMS_FILE="$(mktemp -t selected_params.XXXXXX.toml)"
trap 'rm -f "$TMP_PARAMS_FILE"' EXIT

cargo run --release --bin select_params -- \
  --epsilon "$EPSILON" \
  --delta "$DELTA" \
  --c "$C" \
  --sensitivity "$SENSITIVITY" \
  --d "$D" \
  --n "$N" \
  --out "$TMP_PARAMS_FILE"

echo "Selected parameters:"
cat "$TMP_PARAMS_FILE"

cargo run --release --bin evaluate_params -- --params "$TMP_PARAMS_FILE"
