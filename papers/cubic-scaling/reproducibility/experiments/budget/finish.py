"""Repeat only incomplete pairs on the same matrices with larger resource caps."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import csv,subprocess
assert __debug__
def key(row):return (int(row[0]),int(row[1]))
rows={key(row):row for row in csv.reader(open('refined.csv'))}
assert len(rows)==1536
todo=sorted({i for (i,m),row in rows.items() if row[4]!=row[5]})
print('retained indices for additional enumeration',todo,flush=True)
def rerun(i):
    p=subprocess.run(['./finish','holdout.seed',str(i),str(i+1)],check=True,capture_output=True,text=True)
    return list(csv.reader(p.stdout.splitlines()))
with ThreadPoolExecutor(max_workers=6) as pool:
    for trial in pool.map(rerun,todo):
        for row in trial:
            k=key(row); old=rows[k]
            assert row[:4]==old[:4]
            if old[4]!=old[5]:
                print(k,'gap after repeat',int(row[5])-int(row[4]),'cycles and search steps',row[6:8])
                assert int(old[4])<=int(row[4])<=int(row[5])<=int(old[5])
                rows[k]=row
with open('final.csv','w') as f:
    csv.writer(f,lineterminator='\n').writerows(rows[k] for k in sorted(rows))
