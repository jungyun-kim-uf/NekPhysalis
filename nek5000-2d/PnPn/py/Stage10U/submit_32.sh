#!/bin/bash
# Default: one independent BF analysis job. Optional fourth argument TROOT
# submits the three additional archive reproduction jobs, total four.
set -euo pipefail
[[ $# == 3 || $# == 4 ]] || { echo "Usage: $0 BASE9R BF_P24_CHECKPOINT NEW_OUTPUT [TROOT]"; exit 2; }
pkg=$(cd "$(dirname "$0")" && pwd)
base=$(realpath "$1")
bf=$(realpath "$2")
out=$(realpath -m "$3")
[[ ! -e "$out" ]] || { echo "Output exists: $out"; exit 2; }
ref="$base/bf_reference_t0p4.npz"
src="$base/P8_HARMONIC_HN5_DIV_TARGET"
check() { printf '%s  %s\n' "$1" "$2" | sha256sum --check --status || { echo "Missing or changed: $2" >&2; exit 2; }; }
check f3933c8b72049911f363d11503294f50b21b5ea7ef419cfc9f1e7be976fd1350 "$ref"
check 0d061ca9bbdabc68fb7872b6bf447dfd14a84925c0e85a9e5469e4be942b53f6 "$bf"
check a97a07c3d1d4edfec206658e455f558d9b3c77244b044b4b200353b21c50d387 "$src/set0.f00002"
check d4214a64ab24445c89d5718237a42a6413ffcb6cda94416053b96cc624f955b1 "$src/set0.f00001"
if [[ $# == 4 ]]; then
 troot=$(realpath "$4")
 check fe7a580dc4a319a55dc8863f2aa750dadc76a45a9a410d41f364717811015b88 "$troot/T1_TWO_SHELL/set0.f00004"
 check ef9ae25bf503e08bd9ced013d7d2b92ae62b393826e8ff2bab31cc0886c7028b "$troot/T2_FOUR_SHELL/set0.f00004"
 for n in T1_TWO_SHELL T2_FOUR_SHELL; do
  check 7eb00ec6feef34ad4cb858afdb991195e90c8ac66a9fb69e0b9c16a503bbfca8 "$troot/$n/set0.f00003"
  [[ $(cat "$troot/$n/QH_COMPLETE") == "20000 32" ]] || exit 2
 done
fi
python3 -c 'import numpy, scipy, threadpoolctl'
mkdir "$out"
: > "$out/jobs.txt"
unset SBATCH_ACCOUNT SBATCH_QOS SBATCH_PARTITION SBATCH_ARRAY_INX SBATCH_DEPENDENCY SBATCH_MEM_PER_CPU SBATCH_MEM_PER_NODE
submit() {
 local name=$1; shift
 mkdir "$out/$name"
 local jid
 jid=$(sbatch --parsable --job-name="$name" --chdir="$out/$name" --nodes=1 --ntasks=1 --cpus-per-task=32 "$pkg/run.slurm" "$pkg" --reference "$ref" --out "$out/$name/analysis" "$@")
 printf '%s %s\n' "$jid" "$name" | tee -a "$out/jobs.txt"
}
# A previous BF snapshot, if present, is optional. Header and mesh are checked
# by the analysis. The snapshot secant is not a BDF derivative.
prev="$(dirname "$bf")/set0.f00003"
if [[ -f "$prev" && "$prev" != "$bf" ]]; then
 submit U0_BF_BINARY --field "$bf" --previous "$prev"
else
 submit U0_BF_BINARY --field "$bf"
fi
if [[ $# == 4 ]]; then
 submit U1_9R_REPLAY --field "$src/set0.f00002" --previous "$src/set0.f00001" --expected-sha a97a07c3d1d4edfec206658e455f558d9b3c77244b044b4b200353b21c50d387 --expected-previous-sha d4214a64ab24445c89d5718237a42a6413ffcb6cda94416053b96cc624f955b1
 submit U2_T1_REPLAY --field "$troot/T1_TWO_SHELL/set0.f00004" --previous "$troot/T1_TWO_SHELL/set0.f00003" --expected-sha fe7a580dc4a319a55dc8863f2aa750dadc76a45a9a410d41f364717811015b88 --expected-previous-sha 7eb00ec6feef34ad4cb858afdb991195e90c8ac66a9fb69e0b9c16a503bbfca8
 submit U3_T2_REPLAY --field "$troot/T2_FOUR_SHELL/set0.f00004" --previous "$troot/T2_FOUR_SHELL/set0.f00003" --expected-sha ef9ae25bf503e08bd9ced013d7d2b92ae62b393826e8ff2bab31cc0886c7028b --expected-previous-sha 7eb00ec6feef34ad4cb858afdb991195e90c8ac66a9fb69e0b9c16a503bbfca8
fi
