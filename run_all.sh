#!/usr/bin/env bash
set -euo pipefail

# Binary path (override by passing it as the first arg)
BIN="${1:-./hga_nurbs}"

# You can override these via env vars, e.g. POINTS=400 NOISE=0.02 ./run_all_curves.sh
POINTS="${POINTS:-100}"
NOISE="${NOISE:-0.10}"
GENS="${GENS:-10000}"
POP="${POP:-200}"

CURVES=(
  sin_cos2
  folium
  circle
  ellipse
  lissajous
  arch
  logspi
  epi
  rose
  lemni
  super
  cardioid
)

if [[ ! -x "$BIN" ]]; then
  echo "error: binary '$BIN' not found or not executable" >&2
  exit 1
fi

printf "%s\n" "${CURVES[@]}" | xargs -n1 -P"$(nproc)" -I{} bash -c '"$0" --curve "{}" --points "$1" --noise "$2" --gens "$3" --pop "$4"' "$BIN" "$POINTS" "$NOISE" "$GENS" "$POP"
./make_gifs.sh

echo "All curves done."
