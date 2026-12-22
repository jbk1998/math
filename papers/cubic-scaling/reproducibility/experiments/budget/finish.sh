#!/bin/bash
set -euo pipefail
sed -e 's/scans>500000/scans>100000000/' -e 's/scans>150000/scans>50000000/' -e 's/sets.size()>3000/sets.size()>50000/' -e 's/S\/2}/S}/' -e 's/step<6/step<7/' tighten.cpp > finish.cpp
g++ -std=c++17 -O3 -ftrapv finish.cpp -lcrypto -o finish
python -u finish.py
