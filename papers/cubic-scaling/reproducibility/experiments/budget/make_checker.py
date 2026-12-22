"""Reuse only matrix generation and price proposals. Check all LP certificates again and solve the constrained subproblem using a separate cycle search."""
from pathlib import Path
import csv
trial={}
for a in csv.reader(open('final.csv')):
    i,m,l,u,L,U,cycles,effort,clear,x,s=map(int,a[:11])
    assert L==U and l<=L<=u and clear>L-l and m in [500,1000]
    assert (i,m) not in trial
    trial[i,m]=[s,L]
assert len(trial)==1536
with open('claims.txt','w') as f:
    for i in range(768):print(i,*trial[i,500],*trial[i,1000],file=f)
src=Path("budget.cpp").read_text().split('  I best=solve(0);')[0]
src=src.replace(' for(int seed=begin;', ''' vector<array<I,4>> targets(768);ifstream jobs("claims.txt");
 for(int i=0;i<768;i++){int index;jobs>>index;assert(index==i);for(auto &k:targets[i])jobs>>k;assert(jobs);}
 for(int seed=begin;''')
Path('checker.cpp').write_text(src+Path('check.inc').read_text())
