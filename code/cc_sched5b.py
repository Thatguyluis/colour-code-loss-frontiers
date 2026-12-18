"""d=5 schedule search maximizing (min_basis D_env(0), min_basis D_env(1)): CEGAR on n_l=0 witnesses, and for
schedules with D_env(0) = 4 in both bases compute the exact n_l=1 frontier in both bases (symbolic solver)."""
import sys, json, time, numpy as np
from cegar_sched import Searcher, hooks_of_witness
from cc_circuit import CCCircuit
from cc_envelope import EnvFrontier, D_env_mitm, mitm_frontier
import io, contextlib
d, iters, seed = 5, int(sys.argv[1]), int(sys.argv[2])
rng = np.random.default_rng(seed); S = Searcher(d, 6); t0 = time.time(); best = None
def frontier1(c, basis):
    ef = EnvFrontier(c, 2, basis)
    lts = ef.lifetimes if hasattr(ef, 'lifetimes') else None
    import itertools
    cur = 4; w1 = None
    for A in itertools.combinations(ef.lifetimes, 1):
        w, _ = D_env_mitm(ef, A, wmax=cur)
        if w is not None and (w1 is None or w < w1): w1 = w; cur = w - 1
        if cur < 0: break
    return w1 if w1 is not None else 5
for it in range(iters):
    lay = S.solve(rng)
    if lay in (None, 'INFEASIBLE'): print(lay, flush=True); break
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
        best = (key, lay); json.dump(lay, open("schedule_d5_n1best.json", "w"))
    print(f"it {it}: D0={sc} D1={s1} best={best[0]} ({time.time()-t0:.0f}s)", flush=True)
    if min(s1) >= 3: print("FOUND symmetric-3 schedule"); break
