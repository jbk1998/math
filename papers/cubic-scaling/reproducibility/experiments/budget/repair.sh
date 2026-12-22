#!/bin/bash
set -euo pipefail
python cases_to_check.py > cases.txt
python generate_repair.py
g++ -std=c++17 -O3 -ftrapv repair.cpp -lcrypto -o repair
mkdir -p patch
cat cases.txt | xargs -n5 -P8 bash -c './repair holdout.seed "$@" >patch/"$1"_"$2".csv' _
cat patch/*.csv | sort -t, -k2,2n -k1,1n > witnesses.csv
cut -d, -f1-7 witnesses.csv
