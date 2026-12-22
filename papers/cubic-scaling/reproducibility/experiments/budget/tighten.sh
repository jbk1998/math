#!/bin/bash
set -euo pipefail
python tighten_plan.py > tighten.txt
python - <<'PY'
from pathlib import Path
a=Path('repair.cpp').read_text().split('  int m=atoi(argv[3]);')[0]
a=a.replace('if(argc!=7)return 1;','if(argc!=4)return 1;').replace('end=begin+1','end=atoi(argv[3])').replace(' for(int seed=begin;', ''' vector<array<I,6>> job(768);ifstream jobs("tighten.txt");
 for(int i=0;i<768;i++){int index;jobs>>index;assert(index==i);for(auto &k:job[i])jobs>>k;assert(jobs);}
 for(int seed=begin;''')
a+='  vector<int> inv(n);for(int i=0;i<n;i++)inv[base[i]]=i;I last=0;\n'
Path('tighten.cpp').write_text(a+Path('loop.inc').read_text())
PY
g++ -O3 -Wall -std=c++17 -ftrapv tighten.cpp -lcrypto -o tighten
mkdir -p singles
seq 0 47 | xargs -P8 -n1 bash -c './tighten holdout.seed $((16*$0)) $((16*$0+16)) > singles/$(printf "%02d" "$0").csv'
cat singles/??.csv > refined.csv
wc -l refined.csv
