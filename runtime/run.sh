#!/usr/bin/env bash
set -euo pipefail
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2
work=$(mktemp -d)
cd "$work"
cp -R /input/. .
mkdir -p results
collect() {
  rc=$?
  trap - EXIT
  # Only explicitly selected regular result files; never copy symlinks.
  (cd results && find . -type f -exec cp --parents -- {} /out/ \;) || rc=1
  printf '{"exit_code":%d}\n' "$rc" > /out/status.json
  if [[ -f /out/result.json && ! -L /out/result.json ]]; then
    echo '--- experiment result.json (first 20 KB) ---'
    head -c 20000 /out/result.json
    echo
  fi
  exit "$rc"
}
trap collect EXIT
omc --version | tee /out/omc-version.txt
cp /home/sollab/msl-install.log /out/msl-install.log
python3 -c 'import sys,numpy,scipy,sympy; print(sys.version); print("numpy",numpy.__version__,"scipy",scipy.__version__,"sympy",sympy.__version__)' | tee /out/python-versions.txt
test -f run.mos
omc run.mos 2>&1 | tee /out/omc.log
if [[ -f analyze.py ]]; then
  python3 analyze.py 2>&1 | tee /out/analysis.log
fi
