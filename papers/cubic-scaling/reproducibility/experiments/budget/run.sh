#!/bin/bash
set -euo pipefail
sha256sum --check DESIGN.sha256
python thresholds.py
g++ -O3 -std=c++17 -Wall -ftrapv budget.cpp -lcrypto -o budget
mkdir -p chunks
seq 0 47 | xargs -P8 -n1 bash -c './budget holdout.seed $((16*$0)) $((16*$0+16)) > chunks/$(printf "%02d" "$0").csv'
cat chunks/??.csv > prices.csv
wc -l prices.csv
