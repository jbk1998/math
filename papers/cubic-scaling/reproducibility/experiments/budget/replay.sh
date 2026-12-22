#!/bin/bash
# Run from the root of a clean extracted package.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1
export LC_ALL=C
unset PYTHONOPTIMIZE
mode=${1:-verify}
case "$mode" in quick|verify|full) ;; *) echo 'Use quick, verify or full.' >&2;exit 2;; esac
sha256sum --check SHA256SUMS
sha256sum --check before-holdout.sha256
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cp *.py *.cpp *.inc *.sh *.md *.sha256 *.seed *.txt *.csv "$work/"
cp population.json "$work/expected.json"
cp verified.csv "$work/expected.csv"
cp final.csv "$work/expected-final.csv"
cd "$work"
python thresholds.py
if [[ $mode = full ]]; then
    rm -f prices.csv witnesses.csv final.csv verified.csv
    bash run.sh
fi
python analyze.py >first-pass.txt
python independent.py
if [[ $mode = full ]]; then
    bash repair.sh
    bash tighten.sh
    bash finish.sh
    cmp final.csv expected-final.csv
fi
python score.py >final-pass.txt
cmp population.json expected.json
if [[ $mode != quick ]]; then
    bash verify_all.sh
    cmp verified.csv expected.csv
    python crosscheck.py
    python checkwitness.py
fi
python secondary_stats.py
python headline.py
echo "$mode passed."
