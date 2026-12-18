"""Closure check: the set of schedules with D_env(0) = 3 in both memories must be
closed under the automorphisms of the face set and under the X<->Z duality."""
from itertools import permutations
import sys
FACES=[[1,2,3,4],[0,1,3,5],[3,4,5,6]]
FSET=[frozenset(f) for f in FACES]
auts=[p for p in permutations(range(7)) if {frozenset(p[q] for q in f) for f in FACES}==set(FSET)]
order=[(a&1, a>>1, FACES[a>>1][k]) for a in range(6) for k in range(4)]
def to_map(v): return {order[i]: v[i] for i in range(24)}
def to_vals(m): return tuple(m[key] for key in order)
def apply_aut(v,p):
    m=to_map(v); out={}
    for (k,f,q),l in m.items():
        nf=FSET.index(frozenset(p[x] for x in FACES[f]))
        out[(k,nf,p[q])]=l
    return to_vals(out)
def apply_dual(v):
    m=to_map(v); return to_vals({(1-k,f,q):l for (k,f,q),l in m.items()})
S=set()
for line in open(sys.argv[1]):
    p=line.split()
    if len(p)>=24: S.add(tuple(int(x) for x in p[:24]))
print("set size", len(S), "automorphisms", len(auts))
bad=0
for i,p in enumerate(auts):
    miss=sum(1 for v in S if apply_aut(v,p) not in S)
    print("aut",i,p,"outside the set:",miss, flush=True); bad+=miss
miss=sum(1 for v in S if apply_dual(v) not in S)
print("duality, outside the set:", miss); bad+=miss
print("TOTAL outside:", bad)
