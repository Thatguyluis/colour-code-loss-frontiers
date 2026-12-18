import json, sys, time
from cc_schedsearch import score
lines=[json.loads(l) for l in open(sys.argv[1])][:int(sys.argv[2])]
bad=0; t0=time.time()
for i,lay in enumerate(lines):
    lay=[[tuple(x) for x in L] for L in lay]
    sc,both=score(3,lay,wmax=3)
    if both!=[3,3]: bad+=1; print("DISAGREE", i, both, flush=True)
print("checked", len(lines), "disagreements", bad, f"{time.time()-t0:.0f}s")
