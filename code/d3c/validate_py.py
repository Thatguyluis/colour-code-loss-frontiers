"""Compare C verdicts with d3_all.has_w2 on sample lines '24 vals Zw2 Xw2'."""
import sys, json, time
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..'))
from d3_all import has_w2
from tojson import vals_to_layers
N = int(sys.argv[2]) if len(sys.argv) > 2 else 10**9
bad = n = 0; t0 = time.time()
for line in open(sys.argv[1]):
    p = line.split()
    if len(p) < 26: continue
    v = [int(x) for x in p[:24]]; wz, wx = int(p[24]), int(p[25])
    lay = vals_to_layers(v)
    pz, px = int(has_w2(lay, 'Z')), int(has_w2(lay, 'X'))
    n += 1
    if (pz, px) != (wz, wx):
        bad += 1; print("MISMATCH", v, (wz, wx), (pz, px), flush=True)
    if n >= N: break
print(f"checked {n} mismatches {bad} ({time.time()-t0:.0f}s)")
