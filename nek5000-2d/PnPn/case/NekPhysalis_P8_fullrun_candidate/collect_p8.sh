#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
job="${1:?Usage: bash collect_p8.sh JOB_ID [--full]}"
[[ "$job" =~ ^[0-9]+$ ]]
out="results_p8_${job}"
test -d "$out"
files=()
for f in "full_p8_${job}.out" "full_p8_${job}.err" "build_${job}.log" "$out/trajectory.log"; do
 [[ ! -f "$f" ]] || files+=("$f")
done
while IFS= read -r -d '' f; do files+=("$f"); done < <(find "$out" -maxdepth 1 -type f \( -name '*.csv' -o -name '*.png' \) -print0)
((${#files[@]}))
tar -czf "P8_${job}_analysis.tar.gz" "${files[@]}"
gzip -t "P8_${job}_analysis.tar.gz"
sha256sum "P8_${job}_analysis.tar.gz" > "P8_${job}_SHA256.txt"
if [[ "${2:-}" == "--full" ]]; then
 # Each 1000-step milestone holds 3 BDF2 history states; preserve per milestone separately.
 for end in $(seq 1000 1000 40000); do
  batch=()
  for ((s=end-2;s<=end;s++)); do
   for ((r=0;r<32;r++)); do
    f="$out/s32.step$s.rank$r.bin"
    [[ ! -f "$f" ]] || batch+=("$f")
   done
  done
  if ((${#batch[@]})); then
   name="P8_${job}_checkpoint_${end}.tar.gz"
   tar -czf "$name" "${batch[@]}"
   gzip -t "$name"
   sha256sum "$name" >> "P8_${job}_SHA256.txt"
  fi
 done
fi
