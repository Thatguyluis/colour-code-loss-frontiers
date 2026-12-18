"""d = 7 n_l-aware schedule search targeting d_circ = 6 (Kishony-Fowler reach 6 at d = 7), tiered sound filter.
Per CEGAR candidate: (1) screen D_env(0) >= 6 in both bases (wmax = 5 search; add no-goods from witnesses);
(2) for candidates passing, tiered single-lifetime test with early rejection as soon as a lifetime has D_env(1) <= 4:
    tier 1 same-type ancillas on weight-6 faces (round 0 then 1; Z basis then X; wmax 3 then 4),
    tier 2 same-type ancillas on weight-4 faces, tier 3 data lifetimes, tier 4 opposite-type ancillas (wmax 4);
(3) a survivor has D_env(1) >= 5 in both bases: save schedule_d7_n1best.json, print FOUND, stop.
The best candidate by key (min D0, min D1 found) is saved to schedule_d7_best6.json as the run goes.
Usage: python3 cc_sched7b.py <iters> <seed> <time_box_seconds>"""
import sys, json, time
import numpy as np
from cegar_sched import Searcher, hooks_of_witness
from cc_circuit import CCCircuit
from cc_envelope import EnvFrontier, D_env_mitm
from cc_geom import color_code

d = 7
iters, seed, tbox = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
rng = np.random.default_rng(seed); S = Searcher(d, 6); t0 = time.time(); best = None
data, faces, dc, fc = color_code(d)
w6 = [i for i, f in enumerate(faces) if len(f) == 6]; w4 = [i for i, f in enumerate(faces) if len(f) == 4]

def tiers(c, basis):
    """Lifetimes in test order for one memory basis. Same-type = fault type of the memory (X-anc for Z, Z-anc for X)."""
    same = c.xanc if basis == 'Z' else c.zanc; opp = c.zanc if basis == 'Z' else c.xanc
    t1 = [(same(i), r) for r in (0, 1) for i in w6]
    t2 = [(same(i), r) for r in (0, 1) for i in w4]
    t3 = [(q, -1) for q in range(c.n)]
    t4 = [(opp(i), r) for r in (0, 1) for i in range(len(faces))]
    return [t1, t2, t3, t4]

def survives(c):
    """Return (True, None) if D_env(1) >= 5 in both bases; else (False, (basis, tier, lifetime, weight))."""
    ef = {b: EnvFrontier(c, 2, b) for b in ('Z', 'X')}
    T = {b: tiers(c, b) for b in ('Z', 'X')}
    for b in ('Z', 'X'):
        assert all(A in ef[b].lifetimes for A in T[b][0]), "lifetime format mismatch"
    for wmax in (3, 4):                       # tier 1, cheap pass first
        for b in ('Z', 'X'):
            for A in T[b][0]:
                w, _ = D_env_mitm(ef[b], (A,), wmax=wmax)
                if w is not None: return False, (b, 1, A, w)
    for tier in (1, 2, 3):                    # tiers 2-4 at wmax 4
        for b in ('Z', 'X'):
            for A in T[b][tier]:
                w, _ = D_env_mitm(ef[b], (A,), wmax=4)
                if w is not None: return False, (b, tier + 1, A, w)
    return True, None

for it in range(iters):
    if time.time() - t0 > tbox: print(f"time box reached after {it} candidates ({time.time()-t0:.0f}s)", flush=True); break
    lay = S.solve(rng)
    if lay in (None, 'INFEASIBLE'):
        print(lay, flush=True)
        if lay == 'INFEASIBLE': break
        continue
    c = CCCircuit(d, layers=lay); sc = []; ts = time.time()
    for b in ('Z', 'X'):
        w, wit = D_env_mitm(EnvFrontier(c, 2, b), (), wmax=5)
        if w is None: sc.append(6); continue
        sc.append(w); h = hooks_of_witness(c, lay, wit)
        if h and h not in S.nogoods: S.nogoods.append(h)
    tscreen = time.time() - ts
    key = (min(sc), 0)
    if best is None or key > best[0]:
        best = (key, lay); json.dump(lay, open("schedule_d7_best6.json", "w"))
    if min(sc) < 6:
        tag = " STALLED-AT-5" if sc == [5, 5] else ""
        print(f"it {it}: D0={sc}{tag} tier=0 screen={tscreen:.0f}s ({time.time()-t0:.0f}s)", flush=True); continue
    ok, info = survives(c)
    if ok:
        json.dump(lay, open("schedule_d7_n1best.json", "w")); json.dump(lay, open("schedule_d7_best6.json", "w"))
        print(f"it {it}: D0={sc} D1>=5 both bases. FOUND screen={tscreen:.0f}s ({time.time()-t0:.0f}s)", flush=True); break
    b, tier, A, w = info
    key = (6, w)
    if key > best[0]:
        best = (key, lay); json.dump(lay, open("schedule_d7_best6.json", "w"))
    print(f"it {it}: D0={sc} rejected basis={b} tier={tier} lifetime={A} D1={w} best={best[0]} screen={tscreen:.0f}s ({time.time()-t0:.0f}s)", flush=True)
print("done", flush=True)
