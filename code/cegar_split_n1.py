"""n_l-aware CEGAR on the CSS-split layout: candidates with D_env(0) >= 4 in both bases are scored by D_env(1) in both bases.
Seeds the no-goods from the d_circ-only run's no-goods when available (cegar_split_d5_nogoods.json)."""
import sys, json, time, os, itertools
import numpy as np
from cegar_split import SplitSearcher
from cegar_sched import hooks_of_witness
from cc_circuit import CCCircuit
from cc_envelope import EnvFrontier, D_env_mitm
d, iters, seed, tmax = 5, int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
rng = np.random.default_rng(seed); S = SplitSearcher(d); t0 = time.time(); best = None
if os.path.exists('cegar_split_d5_nogoods.json'):
    S.nogoods = [[tuple((h[0], h[1], tuple(h[2]))) for h in ng] for ng in json.load(open('cegar_split_d5_nogoods.json'))]
def frontier1(c, basis):
    ef = EnvFrontier(c, 2, basis); cur = 4; w1 = None
    for A in itertools.combinations(ef.lifetimes, 1):
        w, _ = D_env_mitm(ef, A, wmax=cur)
        if w is not None and (w1 is None or w < w1): w1 = w; cur = w - 1
        if cur < 0: break
    return w1 if w1 is not None else 5
for it in range(iters):
    if time.time() - t0 > tmax: print("time box reached"); break
    lay = S.solve(rng)
    if lay in (None, 'INFEASIBLE'): print(lay, flush=True); 
    if lay is None: continue
    if lay == 'INFEASIBLE': break
    c = CCCircuit(d, layers=lay); sc = []
    for b in ('Z', 'X'):
        w, wit = D_env_mitm(EnvFrontier(c, 2, b), (), wmax=3)
        if w is None: sc.append(4); continue
        sc.append(w); h = hooks_of_witness(c, lay, wit)
        if h and h not in S.nogoods: S.nogoods.append(h)
    if min(sc) < 4: print(f"it {it}: D0={sc} ({time.time()-t0:.0f}s)", flush=True); continue
    s1 = [frontier1(c, b) for b in ('Z', 'X')]
    key = (min(sc), min(s1))
    if best is None or key > best[0]:
        best = (key, lay); json.dump(lay, open("split_d5_n1best.json", "w"))
    print(f"it {it}: D0={sc} D1={s1} best={best[0]} ({time.time()-t0:.0f}s)", flush=True)
    if min(s1) >= 3: print("FOUND split schedule with D_env(1) >= 3 in both bases"); break
print("best", best[0] if best else None)
