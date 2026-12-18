import sys, random, time
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..'))
from cc_schedsearch import score
from tojson import vals_to_layers
random.seed(3)
rows=[l.split() for l in open(sys.argv[1])]
groups={}
for p in rows: groups.setdefault((p[24],p[25]),[]).append([int(x) for x in p[:24]])
N=int(sys.argv[2]); tot=bad=0; t0=time.time()
for key,pool in sorted(groups.items()):
    pick=random.sample(pool,min(N,len(pool)))
    for v in pick:
        sc,both=score(3,vals_to_layers(v),wmax=3)
        exp=tuple(2 if k=='1' else 3 for k in key)   # 1 = weight-2 exists -> D_env(0)=2 ; 0 -> >=3
        got=tuple(min(b,3) for b in both)
        tot+=1
        if got!=exp: bad+=1; print("MISMATCH",v,key,both,flush=True)
    print(key,"checked",len(pick),f"{time.time()-t0:.0f}s",flush=True)
print("solver check total",tot,"mismatches",bad)
