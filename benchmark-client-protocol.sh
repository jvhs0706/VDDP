#!/usr/bin/env bash
set -euo pipefail

usage() {
	cat <<'EOF'
Usage:
  ./benchmark-client-protocol.sh \
    --d <value...> \
    [--n-ser <value...>] \
    [--repeat <count>] \
    --csv <path> [--release]

Example:
  ./benchmark-client-protocol.sh --d 16 64 256 1024 4096 --n-ser 2 --repeat 5 --csv client-protocol.csv --release
EOF
}

DS=()
NSERS=()
CSV_PATH=""
RELEASE=false
REPEAT=1

while [[ $# -gt 0 ]]; do
	case "$1" in
		--d)
			shift
			while [[ $# -gt 0 && "$1" != --* ]]; do
				DS+=("$1")
				shift
			done
			;;
		--n-ser)
			shift
			while [[ $# -gt 0 && "$1" != --* ]]; do
				NSERS+=("$1")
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

if [[ ${#DS[@]} -eq 0 || -z "$CSV_PATH" ]]; then
	echo "Missing required arguments." >&2
	usage
	exit 1
fi
if [[ ${#NSERS[@]} -eq 0 ]]; then
	NSERS=(2)
fi

if ! [[ "$REPEAT" =~ ^[1-9][0-9]*$ ]]; then
	echo "--repeat must be a positive integer, got: $REPEAT" >&2
	exit 1
fi

for D in "${DS[@]}" "${NSERS[@]}"; do
	if ! [[ "$D" =~ ^[1-9][0-9]*$ ]]; then
		echo "Each --d and --n-ser value must be a positive integer, got: $D" >&2
		exit 1
	fi
done

build_args=(--quiet --bin client-protocol)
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

# Modeled online latency of one client submission (setup is offline and excluded):
#   compute = share+commit + prove + server share check + verify
#   upload  = share commitments + proof (to the verifier) + messages to all servers
#             (seeds for n_ser - 1 servers, one explicit share), all over the client's uplink
#   latency = compute + RTT/2 + 8 * upload_bytes * 1000 / uplink_bps
modeled_latency_ms() {
	local compute_ms="$1"
	local upload_bytes="$2"
	local rtt_ms="$3"
	local uplink_bps="$4"

	awk -v compute_ms="$compute_ms" \
		-v upload_bytes="$upload_bytes" \
		-v rtt_ms="$rtt_ms" \
		-v uplink_bps="$uplink_bps" \
		'BEGIN { printf "%.6f", compute_ms + rtt_ms / 2 + 8 * upload_bytes * 1000 / uplink_bps }'
}

header="dimension,n-ser,repeat,constraints-count,setup-time-ms,share-commit-time-ms,proving-time-ms,server-share-check-time-ms,verifying-time-ms,output-size-kb,server-messages-size-kb,proof-size-kb,upload-size-kb,latency-lan-ms,latency-wifi-ms,latency-mobile-ms,latency-constrained-mobile-ms"
if [[ ! -f "$CSV_PATH" || ! -s "$CSV_PATH" ]]; then
	printf '%s\n' "$header" > "$CSV_PATH"
elif [[ "$(head -n 1 "$CSV_PATH")" != "$header" ]]; then
	echo "Existing CSV '$CSV_PATH' has a different header; use a new file." >&2
	exit 1
fi

rows_added=0
for NSER in "${NSERS[@]}"; do
	for D in "${DS[@]}"; do
		for ((run=1; run<=REPEAT; run++)); do
			protocol_out="$("$BIN_DIR/client-protocol" --d "$D" --n-ser "$NSER" --benchmark-output)"

			constraints_count="$(extract_kv "constraints-count" "$protocol_out")"
			setup_ms="$(extract_kv "setup-time-ms" "$protocol_out")"
			share_ms="$(extract_kv "share-commit-time-ms" "$protocol_out")"
			proving_ms="$(extract_kv "proving-time-ms" "$protocol_out")"
			check_ms="$(extract_kv "server-share-check-time-ms" "$protocol_out")"
			verifying_ms="$(extract_kv "verifying-time-ms" "$protocol_out")"
			output_kb="$(extract_kv "output-size-kb" "$protocol_out")"
			server_messages_kb="$(extract_kv "server-messages-size-kb" "$protocol_out")"
			proof_kb="$(extract_kv "proof-size-kb" "$protocol_out")"

			compute_ms="$(awk -v a="$share_ms" -v b="$proving_ms" -v c="$check_ms" -v d="$verifying_ms" 'BEGIN { printf "%.6f", a + b + c + d }')"
			upload_bytes="$(extract_kv "upload-size-bytes" "$protocol_out")"
			upload_kb="$(extract_kv "upload-size-kb" "$protocol_out")"

			latency_lan_ms="$(modeled_latency_ms "$compute_ms" "$upload_bytes" 1 1000000000)"
			latency_wifi_ms="$(modeled_latency_ms "$compute_ms" "$upload_bytes" 20 20000000)"
			latency_mobile_ms="$(modeled_latency_ms "$compute_ms" "$upload_bytes" 50 10000000)"
			latency_constrained_mobile_ms="$(modeled_latency_ms "$compute_ms" "$upload_bytes" 100 1000000)"

			printf '%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s\n' \
				"$D" "$NSER" "$run" "$constraints_count" "$setup_ms" "$share_ms" "$proving_ms" \
				"$check_ms" "$verifying_ms" "$output_kb" "$server_messages_kb" "$proof_kb" "$upload_kb" \
				"$latency_lan_ms" "$latency_wifi_ms" "$latency_mobile_ms" \
				"$latency_constrained_mobile_ms" >> "$CSV_PATH"

			rows_added=$((rows_added + 1))
			echo "Completed ${rows_added}: d=${D}, n-ser=${NSER}, repeat=${run}/${REPEAT}"
		done
	done
done
