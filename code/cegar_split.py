"""CEGAR schedule search for CSS-split (X block layers 0-5, then Z block 6-11) static two-ancilla schedules."""
import sys, json, time
import numpy as np
from ortools.sat.python import cp_model
from cc_geom import color_code
from cc_circuit import CCCircuit
from cc_envelope import EnvFrontier, D_env_mitm
from cegar_sched import hooks_of_witness

class SplitSearcher:
    def __init__(self, d):
        self.d = d; data, faces, dc, fc = color_code(d); self.n, self.faces = len(data), faces; self.nogoods = []
    def solve(self, rng, time_limit=20):
        n, faces = self.n, self.faces; F = len(faces); m = cp_model.CpModel(); L = {}
        for f in range(F):
            for q in faces[f]:
                L[('X', f, q)] = m.NewIntVar(0, 5, ""); L[('Z', f, q)] = m.NewIntVar(6, 11, "")
        for k in ('X', 'Z'):
            for f in range(F): m.AddAllDifferent([L[(k, f, q)] for q in faces[f]])
            for q in range(n): m.AddAllDifferent([L[(k, f, q)] for f in range(F) if q in faces[f]])
        suf = {}
        def suffix_var(kind, f, S):
            key = (kind, f, S)
            if key in suf: return suf[key]
            comps = []
            for q in S:
                for q2 in faces[f]:
                    if q2 in S: continue
                    b = m.NewBoolVar(""); m.Add(L[(kind, f, q)] > L[(kind, f, q2)]).OnlyEnforceIf(b)
                    m.Add(L[(kind, f, q)] < L[(kind, f, q2)]).OnlyEnforceIf(b.Not()); comps.append(b)
            p = m.NewBoolVar(""); m.AddBoolAnd(comps).OnlyEnforceIf(p); m.AddBoolOr([c.Not() for c in comps]).OnlyEnforceIf(p.Not())
            suf[key] = p; return p
        for ng in self.nogoods: m.AddBoolOr([suffix_var(*h).Not() for h in ng])
        m.Maximize(sum(int(rng.integers(-5, 6)) * v for v in L.values()))
        solver = cp_model.CpSolver(); solver.parameters.max_time_in_seconds = time_limit; solver.parameters.num_workers = 2
        solver.parameters.random_seed = int(rng.integers(1 << 30)); st = solver.Solve(m)
        if st == cp_model.INFEASIBLE: return 'INFEASIBLE'
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE): return None
        layers = [[] for _ in range(12)]
        for (k, f, q), v in L.items(): layers[solver.Value(v)].append((k, f, q))
        return layers

if __name__ == "__main__":
    d, target, iters, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    rng = np.random.default_rng(seed); S = SplitSearcher(d); t0 = time.time(); best = None
    for it in range(iters):
        lay = S.solve(rng)
        if lay in ('INFEASIBLE', None): print(lay, flush=True); break
        c = CCCircuit(d, layers=lay); sc = []; new = 0
        for b in ('Z', 'X'):
            w, wit = D_env_mitm(EnvFrontier(c, 2, b), (), wmax=min(target - 1, 5))
            if w is None: sc.append(target); continue
            sc.append(w); h = hooks_of_witness(c, lay, wit)
            if h and h not in S.nogoods: S.nogoods.append(h); new += 1
        if best is None or min(sc) > best[0]: best = (min(sc), lay); json.dump(lay, open(f"cegar_split_d{d}_best.json", "w"))
        print(f"it {it}: D_env(0)={sc} best={best[0]} nogoods={len(S.nogoods)} (+{new}) ({time.time()-t0:.0f}s)", flush=True)
        if min(sc) >= target: print("TARGET REACHED"); break
