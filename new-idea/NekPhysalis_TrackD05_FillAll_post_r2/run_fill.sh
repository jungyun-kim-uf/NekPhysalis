#!/bin/bash
# Run fill_case.py on every case in chosen.txt, NJOBS at a time. Results: FILL_OUT/<case>/
cd "$(dirname "$0")"
NJOBS=${NJOBS:-${SLURM_CPUS_PER_TASK:-8}}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p FILL_OUT/logs
# Preflight: numpy/scipy must import together (a mismatched module python broke r1 for every case).
chk='import numpy, scipy.special, scipy.spatial; print("python OK:", numpy.__version__, scipy.__version__)'
if ! python3 -c "$chk" 2>/dev/null; then
  export PYTHONNOUSERSITE=1
  python3 -c "$chk" || { echo "numpy/scipy import fails in this python ($(which python3)); stop"; exit 1; }
  echo "using PYTHONNOUSERSITE=1"
fi
which python3
[ -s chosen.txt ] || { echo "chosen.txt missing: run python3 find_cases.py <run dirs> first"; exit 1; }
awk -F'\t' '{print $1"\t"$2}' chosen.txt | xargs -P "$NJOBS" -d '\n' -I{} env FILL_ARGS="$FILL_ARGS" bash -c '
  n=$(printf "%s" "{}" | cut -f1); d=$(printf "%s" "{}" | cut -f2)
  if [ -f "FILL_OUT/$n/FILL_COMPLETE.json" ]; then echo "skip $n (done)"; exit 0; fi
  python3 fill_case.py "$d" --name "$n" --out "FILL_OUT/$n" $FILL_ARGS > "FILL_OUT/logs/$n.log" 2>&1 \
    && tail -1 "FILL_OUT/logs/$n.log" || echo "FAILED $n (see FILL_OUT/logs/$n.log)"'
ok=$(ls FILL_OUT/*/FILL_COMPLETE.json 2>/dev/null | wc -l); tot=$(wc -l < chosen.txt)
echo "FILL done: $ok/$tot cases complete"
cp manifest.csv chosen.txt FILL_OUT/ 2>/dev/null
tar czf FILL_OUT.tar.gz FILL_OUT && echo "send back: $(pwd)/FILL_OUT.tar.gz"
