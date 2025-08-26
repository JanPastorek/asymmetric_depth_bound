#!/usr/bin/env bash
# usage: ./check_indices.sh START STOP [CHECKPOINT_DIR]

start=$1
stop=$2
dir=${3:-candidate_checkpoints}

# gather computed indices
mapfile -t computed < <(
  ls "$dir"/combination_*.txt 2>/dev/null \
    | sed -E 's/.*combination_([0-9]+)\.txt/\1/' \
    | sort -n
)

# find missing in range
missing=()
for ((i=start; i<=stop; i++)); do
  if ! printf '%s\n' "${computed[@]}" | grep -qx "$i"; then
    missing+=("$i")
  fi
done

echo "Missing indices in $start:$stop → ${missing[*]}"
