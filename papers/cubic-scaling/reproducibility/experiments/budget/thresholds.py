"""Generate integer cutoffs for the geometric skip comparisons, no rounding."""
from pathlib import Path
import struct
z=1<<64
t=[]
for k in range(1,10001):
 z*=255
 t.append(z>>(8*k))
assert all(a>=b for a,b in zip(t,t[1:])) and t[-1]>0
Path('thresholds.bin').write_bytes(struct.pack('<10000Q',*t))
