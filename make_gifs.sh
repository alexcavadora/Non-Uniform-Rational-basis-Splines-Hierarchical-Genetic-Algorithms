#!/usr/bin/env bash
set -euo pipefail

# Tunables (override via env): e.g. DELAY=4 SCALE=1200 ./make_gifs.sh
DELAY="${DELAY:-6}"          # ImageMagick delay in 1/100s per frame (6 => ~16.7 FPS)
FPS="${FPS:-12}"             # ffmpeg fallback: frames per second
SCALE="${SCALE:-0}"          # 0 = keep original; or width px (keeps aspect), e.g. 1200


shopt -s nullglob
for gen_dir in results/*/generations; do
  curve_dir="$(dirname "$gen_dir")"
  curve_name="$(basename "$curve_dir")"
  out_gif="${curve_dir}/${curve_name}_evolution.gif"

  # Gather frames (assumes zero-padded names, e.g. 00000_results.png)
  mapfile -t frames < <(printf '%s\n' "$gen_dir"/*_results.png | sort)
  if (( ${#frames[@]} == 0 )); then
    echo "No frames in $gen_dir, skipping."
    continue
  fi

  echo "Making GIF for ${curve_name} (${#frames[@]} frames) -> ${out_gif}"

  if $have_magick; then
    if command -v magick >/dev/null 2>&1; then
      if [[ "$SCALE" != "0" ]]; then
        magick -delay "$DELAY" -loop 0 "${frames[@]}" -resize "${SCALE}" "${out_gif}"
      else
        magick -delay "$DELAY" -loop 0 "${frames[@]}" "${out_gif}"
      fi
    else
      if [[ "$SCALE" != "0" ]]; then
        convert -delay "$DELAY" -loop 0 "${frames[@]}" -resize "${SCALE}" "${out_gif}"
      else
        convert -delay "$DELAY" -loop 0 "${frames[@]}" "${out_gif}"
      fi
    fi
  else
    tmp_list="$(mktemp)"
    for f in "${frames[@]}"; do
      printf "file '%s'\n" "$f" >> "$tmp_list"
    done
    if [[ "$SCALE" != "0" ]]; then
      ffmpeg -hide_banner -loglevel error -y -f concat -safe 0 -i "$tmp_list" \
        -vf "fps=${FPS},scale=${SCALE}:-1:flags=lanczos,split[s0][s1];[s0]palettegen=reserve_transparent=off[p];[s1][p]paletteuse=new=1" \
        "$out_gif"
    else
      ffmpeg -hide_banner -loglevel error -y -f concat -safe 0 -i "$tmp_list" \
        -vf "fps=${FPS},split[s0][s1];[s0]palettegen=reserve_transparent=off[p];[s1][p]paletteuse=new=1" \
        "$out_gif"
    fi
    rm -f "$tmp_list"
  fi
done
