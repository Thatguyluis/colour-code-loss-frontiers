"""CSS-split schedules for the colour code: all X checks in 6 layers, then all Z checks in 6 layers (depth 12).
Static and Mid-SWAP (swap after each check's first CX; first qubits distinct within the X block and within the
Z block, so every data site is swapped at least once per round when F = n... here F < n so some sites are
swapped by X only, Z only, both or neither; alternate rounds use a second schedule)."""
import sys, json, time
import numpy as np
from ortools.sat.python import cp_model
from cc_geom import color_code
from rolecirc import RoleCircuit, verify_noiseless

def find_split(d, rng, D=6, time_limit=4, distinct_first=True, forbid_first=()):
    data, faces, dc, fc = color_code(d); n, F = len(data), len(faces)
    out = []
    for kind in ('X', 'Z'):
        m = cp_model.CpModel(); L = {}
        for f in range(F):
            for q in faces[f]: L[(f, q)] = m.NewIntVar(0, D-1, "")
        for f in range(F): m.AddAllDifferent([L[(f, q)] for q in faces[f]])
        for q in range(n): m.AddAllDifferent([L[(f, q)] for f in range(F) if q in faces[f]])
        if distinct_first:
            first = {}
            for f in range(F):
                bs = []
                for q in faces[f]:
                    b = m.NewBoolVar(""); first[(f, q)] = b; bs.append(b)
                    for q2 in faces[f]:
                        if q2 != q: m.Add(L[(f, q)] < L[(f, q2)]).OnlyEnforceIf(b)
                m.Add(sum(bs) == 1)
            for q in range(n):
                m.Add(sum(first[(f, q)] for f in range(F) if q in faces[f]) <= 1)
                if q in forbid_first:
                    for f in range(F):
                        if q in faces[f]: m.Add(first[(f, q)] == 0)
        m.Maximize(sum(int(rng.integers(-5, 6)) * v for v in L.values()))
        solver = cp_model.CpSolver(); solver.parameters.max_time_in_seconds = time_limit; solver.parameters.num_workers = 2
        solver.parameters.random_seed = int(rng.integers(1 << 30))
        st = solver.Solve(m)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE): return None
        layers = [[] for _ in range(D)]
        for (f, q), v in L.items(): layers[solver.Value(v)].append((kind, f, q))
        out += layers
    return out

def sched_static(A, B=None):
    A = [[tuple(g) for g in L] for L in A]; B = A if B is None else [[tuple(g) for g in L] for L in B]
    f = lambda r: A if r % 2 == 0 else B
    f.__name__ = "split"; return f

def sched_mid(A, B):
    def build(L):
        out = []; seen = set()
        for lay in L:
            out.append([tuple(g) for g in lay])
            sw = []
            for (k, f, q) in lay:
                if (k, f) not in seen: seen.add((k, f)); sw.append(('SWAP', k, f, q))
            if sw: out.append(sw)
        return out
    FA, FB = build(A), build(B)
    f = lambda r: FA if r % 2 == 0 else FB
    f.__name__ = "splitmid"; return f

def make_rc(d, sched, name):
    data, faces, dc, fc = color_code(d); n = len(data)
    rc = RoleCircuit(n, faces, faces, sched, list(range(n)), list(range(n)), name=name)
    rc.d = d; rc.faces = faces; return rc

if __name__ == "__main__":
    d = int(sys.argv[1]); trials = int(sys.argv[2]); seed = int(sys.argv[3]); mode = sys.argv[4]  # static | mid
    rng = np.random.default_rng(seed)
    from env_rc import EnvRC
    best = None; t0 = time.time()
    for t in range(trials):
        A = find_split(d, rng, distinct_first=(mode == 'mid'))
        B = find_split(d, rng, distinct_first=(mode == 'mid'))
        if A is None or B is None: print("none", flush=True); continue
        rc = make_rc(d, sched_static(A, B) if mode == 'static' else sched_mid(A, B), f"cc{d}+{mode}split")
        if any(len(verify_noiseless(rc, 4, b)[0]) for b in ('Z', 'X')): print("INVALID", flush=True); continue
        sc = []
        for b in ('Z', 'X'):
            ef = EnvRC(rc, 2, b); w, _ = ef.D_env((), wmax=4); sc.append(w if w is not None else 5)
        s = min(sc)
        if best is None or s > best[0]:
            best = (s, A, B); json.dump({'A': A, 'B': B}, open(f"split_{mode}_d{d}_best.json", "w"))
        print(f"trial {t}: D0={sc} best={best[0]} ({time.time()-t0:.0f}s)", flush=True)
    print("BEST", best[0])
