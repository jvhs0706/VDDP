#!/usr/bin/env bash
# Build the emp-zk (QuickSilver) discrete Laplace samplers (VDDLM and Noisette's
# cumulative-distribution lookup sampler) and their pinned emp-toolkit dependencies
# into a local prefix (no sudo required).
#
#   bash baseline/scripts/build_emp_samplers.sh
#   EMP_PREFIX=/some/prefix JOBS=8 bash baseline/scripts/build_emp_samplers.sh
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SAMPLERS_DIR="$(cd "$HERE/../emp-samplers" && pwd)"
PREFIX="${EMP_PREFIX:-$SAMPLERS_DIR/emp-install}"
SRC="$PREFIX/src"
JOBS="${JOBS:-4}"

declare -A PIN=(
  [emp-tool]=11093a7d2160e7e7a4dcae3ffd9e6935bf2b8c1c
  [emp-ot]=52b32c8371c09c1567e3d650c0f0adfbb229a270
  [emp-zk]=73ab193a923d4c122be5a4f6bc1fe4f617966b02
)

mkdir -p "$SRC"
for r in emp-tool emp-ot emp-zk; do
  [ -d "$SRC/$r/.git" ] || git clone -q "https://github.com/emp-toolkit/$r.git" "$SRC/$r"
  git -C "$SRC/$r" checkout -q --force "${PIN[$r]}"
done

for r in emp-tool emp-ot emp-zk; do
  rm -rf "$SRC/$r/build"
  cmake -S "$SRC/$r" -B "$SRC/$r/build" -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_INSTALL_PREFIX="$PREFIX" -DCMAKE_PREFIX_PATH="$PREFIX" > "$SRC/$r.cmake.log"
  if [ "$r" != emp-ot ]; then
    cmake --build "$SRC/$r/build" --target "$r" -j "$JOBS" > "$SRC/$r.build.log"
  fi
  cmake --install "$SRC/$r/build" > /dev/null
done

rm -rf "$SAMPLERS_DIR/build"
mkdir -p "$SAMPLERS_DIR/build"
cmake -S "$SAMPLERS_DIR" -B "$SAMPLERS_DIR/build" -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_PREFIX_PATH="$PREFIX" > "$SAMPLERS_DIR/build/cmake.log" 2>&1 || {
  tail -30 "$SAMPLERS_DIR/build/cmake.log"; exit 1; }
cmake --build "$SAMPLERS_DIR/build" -j "$JOBS" --target bench_dlap bench_vddlm
echo "built: $SAMPLERS_DIR/build/bin/{bench_dlap,bench_vddlm}"
