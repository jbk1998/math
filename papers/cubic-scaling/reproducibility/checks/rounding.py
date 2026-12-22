"""Rebuild the enlarged Appendix O search in a temporary folder.

Linux/WSL, Python 3.11+, g++ with OpenSSL development headers. No private
files required. Use an optional argument for the unpacked budget folder.
"""
import csv
import io
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

if not __debug__ or sys.byteorder != "little":
    raise RuntimeError("Enable assertions and use a little-endian system")
SOURCE = (Path(sys.argv[1]) if len(sys.argv)>1 else
          Path(__file__).resolve().parents[1]/'experiments'/'budget')


def rows(text):
    return [tuple(map(int, r)) for r in csv.reader(io.StringIO(text))]


def run():
    with TemporaryDirectory() as folder:
        job = Path(folder)
        for name in ['budget.cpp', 'thresholds.py', 'check.inc', 'final.csv',
                     'make_checker.py', 'holdout.seed']:
            shutil.copyfile(SOURCE/name, job/name)
        def call(*args):
            return subprocess.check_output(args, cwd=job, text=True)
        call(sys.executable, '-E', 'thresholds.py')
        call(sys.executable, '-E', 'make_checker.py')
        code = (job/'checker.cpp').read_text()
        changes = [
            ('if(!attempt)room=0;', 'if(!attempt)room=0; else {assert(u>=0);room+=2*n;}'),
            ('I answer=INF;', 'I answer=INF; int close=0;'),
            ('if(count>=m && sum+R0+u*(count-moves)<answer){',
             '''if(count>=m && sum+R0+u*(count-moves)<=target+2*n)assert(++close==1);
    if(count>=m && sum+R0+u*(count-moves)<answer){'''),
            ('assert(hits>=m && amount-best==target);',
             'assert(close==1 && hits>=m && amount-best==target);')]
        for old, new in changes:
            assert code.count(old)==1
            code=code.replace(old,new)
        (job/'wide.cpp').write_text(code)
        call('g++','-std=c++17','-O3','-Wall','-ftrapv','wide.cpp','-lcrypto','-o','wide')
        def batch(i):
            return call('./wide','holdout.seed',str(i),str(i+16))
        with ThreadPoolExecutor(4) as pool:
            actual = rows(''.join(pool.map(batch,range(0,768,16))))
    expected = rows((SOURCE/'verified.csv').read_text())
    assert [r[:4] for r in expected]==[r[:4] for r in actual]
    assert len(actual)==1536
    print("Unique through T+2n for all 1,536 quota cases. Counts are paired by matrix.")
    for m,hits in [(500,182),(1000,425)]:
        trial = [r for r in actual if r[1]==m]
        assert [r[0] for r in trial]==list(range(768))
        over = sorted(r[3]-m for r in trial)
        assert min(over)>=0 and over.count(0)==hits
        print(m, 'exact', hits, 'overshoot', 768-hits, 'median excess rows',
              (over[383]+over[384])/2, 'rank 730', over[729], 'max', over[-1])


if __name__=='__main__':
    run()
