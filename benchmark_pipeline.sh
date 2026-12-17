#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat <<'EOF'
Usage:
  ./benchmark_pipeline.sh \
    --epsilon <value...> \
    --delta <value...> \
    --c <value...> \
    [--sensitivity <value...>] \
    --d <value...> \
    --n <value...> \
    [--repeat <count>] \
    [--analysis-only] [--cap-epsilon] \
    --csv <path> [--release]

Example:
  ./benchmark_pipeline.sh --epsilon 1.0 --delta 1e-6 --c 0.1 --sensitivity 1 --d 256 --n 4 --repeat 3 --csv benchmark.csv --release

Multiple values example:
  ./benchmark_pipeline.sh \
    --epsilon 1e-3 1e-2 1e-1 1 \
    --delta 1e-6 \
    --c 0.1 \
    --sensitivity 1 \
    --n 2 4 \
    --d 16 64 256 \
    --repeat 2 \
    --csv benchmark.csv --release
EOF
}

EPSILONS=()
DELTAS=()
CS=()
SENSITIVITIES=()
DS=()
NS=()
CSV_PATH=""
RELEASE=false
REPEAT=1
ANALYSIS_ONLY=false
# --cap-epsilon: choose the design epsilon (in [CAP_FLOOR * eps, eps]) whose parameters are the
# cheapest with realized eps_hat <= eps and delta_hat <= delta (Theorem 4.1), so our guarantee is
# never weaker than a baseline run at the same epsilon.
CAP_EPSILON=false
# Lowest design epsilon tried by --cap-epsilon, as a fraction of the target.
CAP_FLOOR=0.9

while [[ $# -gt 0 ]]; do
  case "$1" in
    --epsilon)
      shift
      while [[ $# -gt 0 && "$1" != --* ]]; do
        EPSILONS+=("$1")
        shift
      done
      ;;
    --delta)
      shift
      while [[ $# -gt 0 && "$1" != --* ]]; do
        DELTAS+=("$1")
        shift
      done
      ;;
    --c)
      shift
      while [[ $# -gt 0 && "$1" != --* ]]; do
        CS+=("$1")
        shift
      done
      ;;
    --sensitivity)
      shift
      while [[ $# -gt 0 && "$1" != --* ]]; do
        SENSITIVITIES+=("$1")
        shift
      done
      ;;
    --d)
      shift
      while [[ $# -gt 0 && "$1" != --* ]]; do
        DS+=("$1")
        shift
      done
      ;;
    --n)
      shift
      while [[ $# -gt 0 && "$1" != --* ]]; do
        NS+=("$1")
        shift
      done
      ;;
    --csv)
      CSV_PATH="$2"
      shift 2
      ;;
    --repeat)
      REPEAT="$2"
      shift 2
      ;;
    --release)
      RELEASE=true
      shift
      ;;
    --cap-epsilon)
      CAP_EPSILON=true
      shift
      ;;
    --analysis-only)
      ANALYSIS_ONLY=true
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "Unknown argument: $1" >&2
      usage
      exit 1
      ;;
  esac
done

if [[ ${#SENSITIVITIES[@]} -eq 0 ]]; then
  SENSITIVITIES=("1")
fi

if [[ ${#EPSILONS[@]} -eq 0 || ${#DELTAS[@]} -eq 0 || ${#CS[@]} -eq 0 || ${#DS[@]} -eq 0 || ${#NS[@]} -eq 0 || -z "$CSV_PATH" ]]; then
  echo "Missing required arguments." >&2
  usage
  exit 1
fi

if ! [[ "$REPEAT" =~ ^[1-9][0-9]*$ ]]; then
  echo "--repeat must be a positive integer, got: $REPEAT" >&2
  exit 1
fi

if [[ "$ANALYSIS_ONLY" == true && "$REPEAT" != "1" ]]; then
  echo "--repeat is not supported with --analysis-only; use one row per parameter combination." >&2
  exit 1
fi

build_args=(--quiet --bin select_params --bin evaluate_params)
if [[ "$ANALYSIS_ONLY" == false ]]; then
  build_args+=(--bin vddp)
fi
if [[ "$RELEASE" == true ]]; then
  build_args+=(--release)
  BIN_DIR="target/release"
else
  BIN_DIR="target/debug"
fi
cargo build "${build_args[@]}"

extract_kv() {
  local key="$1"
  local text="$2"
  local value
  value="$(printf '%s\n' "$text" | sed -n "s/^${key}=//p" | tail -n 1)"
  if [[ -z "$value" ]]; then
    echo "Failed to extract key '${key}' from output:" >&2
    printf '%s\n' "$text" >&2
    exit 1
  fi
  printf '%s' "$value"
}

modeled_latency_ms() {
  local proving_ms="$1"
  local verifying_ms="$2"
  local output_bytes="$3"
  local proof_bytes="$4"
  local rtt_ms="$5"
  local uplink_bps="$6"

  awk -v proving_ms="$proving_ms" \
    -v verifying_ms="$verifying_ms" \
    -v message_bytes="$((output_bytes + proof_bytes))" \
    -v rtt_ms="$rtt_ms" \
    -v uplink_bps="$uplink_bps" \
    'BEGIN { printf "%.6f", proving_ms + verifying_ms + rtt_ms / 2 + 8 * message_bytes * 1000 / uplink_bps }'
}

tmp_dir="$(mktemp -d)"
trap 'rm -rf "$tmp_dir"' EXIT

analysis_header="number-of-clients-n,number-of-bins-d,ideal-epsilon,ideal-delta,parameter-generation-sensitivity,parameter-generation-c,ideal-expected-absolute-error,ideal-expected-squared-error,real-epsilon,real-delta,coins-per-dim,design-epsilon"
full_header="number-of-clients-n,number-of-bins-d,ideal-epsilon,ideal-delta,parameter-generation-sensitivity,parameter-generation-c,ideal-expected-absolute-error,ideal-expected-squared-error,real-epsilon,real-delta,coins-per-dim,actual-average-absolute-error,actual-average-squared-error,constraints-count,setup-time-ms,proving-time-ms,output-size-kb,proof-size-kb,verifying-time-ms,latency-lan-ms,latency-wifi-ms,design-epsilon"
header="$full_header"
if [[ "$ANALYSIS_ONLY" == true ]]; then
  header="$analysis_header"
fi

if [[ ! -f "$CSV_PATH" || ! -s "$CSV_PATH" ]]; then
  printf '%s\n' "$header" > "$CSV_PATH"
elif [[ "$(head -n 1 "$CSV_PATH")" != "$header" ]]; then
  echo "Existing CSV '$CSV_PATH' has a different header; use a new file." >&2
  exit 1
fi

rows_added=0
for EPSILON in "${EPSILONS[@]}"; do
  for DELTA in "${DELTAS[@]}"; do
    for C in "${CS[@]}"; do
      for SENSITIVITY in "${SENSITIVITIES[@]}"; do
        for D in "${DS[@]}"; do
          for N in "${NS[@]}"; do
            params_path="$tmp_dir/selected_params_${rows_added}.toml"

            # Sets feasible=0 if select_params finds no parameters (e.g. nu above the circuit limit).
            select_and_evaluate() {
              feasible=1
              if ! select_out="$("$BIN_DIR/select_params" \
                --epsilon "$1" \
                --delta "$DELTA" \
                --c "$C" \
                --sensitivity "$SENSITIVITY" \
                --d "$D" \
                --n "$N" \
                --out "$params_path" \
                --benchmark-output)"; then
                feasible=0
                return 0
              fi
              eval_out="$("$BIN_DIR/evaluate_params" --params "$params_path" --benchmark-output)"
              real_epsilon="$(extract_kv "real-epsilon" "$eval_out")"
              real_delta="$(extract_kv "real-delta" "$eval_out")"
              coins_per_dim="$(extract_kv "coins-per-dim" "$eval_out")"
            }

            design_epsilon="$EPSILON"
            select_and_evaluate "$design_epsilon"
            # ideal-* columns describe the target epsilon (first selection uses it directly).
            ideal_epsilon="$(extract_kv "ideal-epsilon" "$select_out")"
            ideal_delta="$(extract_kv "ideal-delta" "$select_out")"
            generation_sensitivity="$(extract_kv "parameter-generation-sensitivity" "$select_out")"
            generation_c="$(extract_kv "parameter-generation-c" "$select_out")"
            ideal_abs_err="$(extract_kv "ideal-expected-absolute-error" "$select_out")"
            ideal_sq_err="$(extract_kv "ideal-expected-squared-error" "$select_out")"

            if [[ "$CAP_EPSILON" == true ]]; then
              # Scan design epsilons in [CAP_FLOOR * eps, eps] (steps of x0.995) and keep the
              # cheapest parameter set whose realized guarantee satisfies eps_hat <= eps and
              # delta_hat <= delta (ties: the larger design epsilon, i.e. less noise).
              best_coins=""
              while true; do
                if [[ "$feasible" == 1 ]] \
                   && awk -v r="$real_epsilon" -v t="$EPSILON" -v rd="$real_delta" -v td="$DELTA" \
                     'BEGIN { exit !(r <= t && rd <= td) }' \
                   && { [[ -z "$best_coins" ]] || (( coins_per_dim < best_coins )); }; then
                  best_coins="$coins_per_dim"
                  best_design="$design_epsilon"
                  best_real_epsilon="$real_epsilon"
                  best_real_delta="$real_delta"
                  cp "$params_path" "$params_path.best"
                fi
                design_epsilon="$(awk -v e="$design_epsilon" 'BEGIN { printf "%.17g", e * 0.995 }')"
                if ! awk -v e="$design_epsilon" -v t="$EPSILON" -v f="$CAP_FLOOR" \
                     'BEGIN { exit !(e >= f * t) }'; then
                  break
                fi
                select_and_evaluate "$design_epsilon"
              done
              if [[ -z "$best_coins" ]]; then
                echo "Could not calibrate eps_hat <= ${EPSILON} with design epsilon >= ${CAP_FLOOR} * eps" >&2
                exit 1
              fi
              coins_per_dim="$best_coins"
              design_epsilon="$best_design"
              real_epsilon="$best_real_epsilon"
              real_delta="$best_real_delta"
              mv "$params_path.best" "$params_path"
            fi

            if [[ "$ANALYSIS_ONLY" == true ]]; then
              printf '%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s\n' \
                "$N" \
                "$D" \
                "$ideal_epsilon" \
                "$ideal_delta" \
                "$generation_sensitivity" \
                "$generation_c" \
                "$ideal_abs_err" \
                "$ideal_sq_err" \
                "$real_epsilon" \
                "$real_delta" \
                "$coins_per_dim" \
                "$design_epsilon" >> "$CSV_PATH"

              rows_added=$((rows_added + 1))
              echo "Completed ${rows_added}: epsilon=${EPSILON}, delta=${DELTA}, c=${C}, sensitivity=${SENSITIVITY}, d=${D}, n=${N}, mode=analysis-only"
              continue
            fi

            for ((r=1; r<=REPEAT; r++)); do
              prove_out="$("$BIN_DIR/vddp" --params "$params_path" --benchmark-output)"

              setup_ms="$(extract_kv "setup-time-ms" "$prove_out")"
              proving_ms="$(extract_kv "proving-time-ms" "$prove_out")"
              output_size_bytes="$(extract_kv "output-size-bytes" "$prove_out")"
              output_size_kb="$(extract_kv "output-size-kb" "$prove_out")"
              proof_size_bytes="$(extract_kv "proof-size-bytes" "$prove_out")"
              proof_size_kb="$(extract_kv "proof-size-kb" "$prove_out")"
              verifying_ms="$(extract_kv "verifying-time-ms" "$prove_out")"
              actual_avg_abs_err="$(extract_kv "actual-average-absolute-error" "$prove_out")"
              actual_avg_sq_err="$(extract_kv "actual-average-squared-error" "$prove_out")"
              constraints_count="$(extract_kv "constraints-count" "$prove_out")"
              latency_lan_ms="$(modeled_latency_ms "$proving_ms" "$verifying_ms" "$output_size_bytes" "$proof_size_bytes" 1 1000000000)"
              latency_wifi_ms="$(modeled_latency_ms "$proving_ms" "$verifying_ms" "$output_size_bytes" "$proof_size_bytes" 20 20000000)"

              printf '%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s\n' \
                "$N" \
                "$D" \
                "$ideal_epsilon" \
                "$ideal_delta" \
                "$generation_sensitivity" \
                "$generation_c" \
                "$ideal_abs_err" \
                "$ideal_sq_err" \
                "$real_epsilon" \
                "$real_delta" \
                "$coins_per_dim" \
                "$actual_avg_abs_err" \
                "$actual_avg_sq_err" \
                "$constraints_count" \
                "$setup_ms" \
                "$proving_ms" \
                "$output_size_kb" \
                "$proof_size_kb" \
                "$verifying_ms" \
                "$latency_lan_ms" \
                "$latency_wifi_ms" \
                "$design_epsilon" >> "$CSV_PATH"

              rows_added=$((rows_added + 1))
              echo "Completed ${rows_added}: epsilon=${EPSILON}, delta=${DELTA}, c=${C}, sensitivity=${SENSITIVITY}, d=${D}, n=${N}, repeat=${r}/${REPEAT}"
            done
          done
        done
      done
    done
  done
done

echo "Appended ${rows_added} benchmark row(s) to $CSV_PATH"
