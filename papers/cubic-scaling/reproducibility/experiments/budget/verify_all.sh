#!/bin/bash
set -euo pipefail
python make_checker.py
g++ -O3 -Wall -ftrapv -std=c++17 checker.cpp -lcrypto -o checker
mkdir -p checked
seq 0 47 | xargs -P8 -n1 bash -c './checker holdout.seed $((16*$0)) $((16*$0+16)) > checked/$(printf "%02d" "$0").csv'
cat checked/??.csv > verified.csv
wc -l verified.csv
