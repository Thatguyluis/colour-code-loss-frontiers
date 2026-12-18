"""Exact solver (cc_schedsearch.score) on C-rated schedules."""
import sys, json, random, time
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..'))
from cc_schedsearch import score
from tojson import vals_to_layers
random.seed(int(sys.argv[3]) if len(sys.argv)>3 else 1)
want = sys.argv[1]   # 'both' or 'zonly'
N = int(sys.argv[2])
if want == 'both':
    pool=[[int(x) for x in l.split()[:24]] for l in open('d3_both3_vals.txt')]
    expect=(3,3)
else:
    pool=[]
    for l in open('d3_sample_vals.txt'):
        p=l.split()
        if p[24]=='0' and p[25]=='1': pool.append([int(x) for x in p[:24]])
    expect=(3,2)
pick=random.sample(pool,N); bad=0; t0=time.time()
for i,v in enumerate(pick):
    sc,both=score(3,vals_to_layers(v),wmax=3)
    ok = (both[0]>=3)==(expect[0]>=3) and (both[1]>=3)==(expect[1]>=3) and (expect[1]!=2 or both[1]==2)
    if not ok: bad+=1; print("MISMATCH",v,both,flush=True)
    if i%25==0: print(i,both,f"{time.time()-t0:.0f}s",flush=True)
print(f"{want}: checked {N} pool {len(pool)} mismatches {bad} ({time.time()-t0:.0f}s)")
