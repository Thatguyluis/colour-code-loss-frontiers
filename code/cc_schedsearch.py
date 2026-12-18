"""Search schedules maximising min(D_env^Z(0), D_env^X(0)) (circuit distance for both memories)."""
import sys, json, random, time
import numpy as np
from ortools.sat.python import cp_model
from cc_geom import color_code
from cc_circuit import CCCircuit
from cc_envelope import EnvFrontier, D_env_mitm

def find_schedule_random(d, D, rng, time_limit=4):
    data, faces, dc, fc = color_code(d); n, F = len(data), len(faces)
    m = cp_model.CpModel(); L = {}
    for f in range(F):
        for q in faces[f]:
            L[('X', f, q)] = m.NewIntVar(0, D-1, f"x{f}_{q}"); L[('Z', f, q)] = m.NewIntVar(0, D-1, f"z{f}_{q}")
    for f in range(F):
        m.AddAllDifferent([L[('X', f, q)] for q in faces[f]]); m.AddAllDifferent([L[('Z', f, q)] for q in faces[f]])
    for q in range(n):
        m.AddAllDifferent([L[(k, f, q)] for f in range(F) if q in faces[f] for k in ('X', 'Z')])
    for f in range(F):
        for g in range(F):
            S = sorted(set(faces[f]) & set(faces[g]))
            if not S: continue
            bs = []
            for q in S:
                b = m.NewBoolVar(""); m.Add(L[('X', f, q)] < L[('Z', g, q)]).OnlyEnforceIf(b); m.Add(L[('X', f, q)] > L[('Z', g, q)]).OnlyEnforceIf(b.Not()); bs.append(b)
            h = m.NewIntVar(0, len(S), ""); m.Add(sum(bs) == 2*h)
    # random objective for diversity
    m.Maximize(sum(int(rng.integers(-5, 6)) * v for v in L.values()))
    solver = cp_model.CpSolver(); solver.parameters.max_time_in_seconds = time_limit; solver.parameters.num_workers = 2
    solver.parameters.random_seed = int(rng.integers(1 << 30))
    st = solver.Solve(m)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE): return None
    layers = [[] for _ in range(D)]
    for (k, f, q), v in L.items(): layers[solver.Value(v)].append((k, f, q))
    return layers

def score(d, layers, wmax=4):
    c = CCCircuit(d, layers=layers)
    out = []
    for basis in ('Z', 'X'):
        ef = EnvFrontier(c, 2, basis)
        w, _ = D_env_mitm(ef, (), wmax=wmax)
        out.append(w if w is not None else wmax + 1)
    return min(out), out

if __name__ == "__main__":
    d = int(sys.argv[1]); trials = int(sys.argv[2]); D = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    rng = np.random.default_rng(int(sys.argv[4]) if len(sys.argv) > 4 else 0)
    best = None; seen = set(); t0 = time.time()
    for t in range(trials):
        lay = find_schedule_random(d, D, rng)
        if lay is None: print("no schedule", flush=True); continue
        key = json.dumps(sorted(sorted(map(list, L)) for L in lay))
        if key in seen: continue
        seen.add(key)
        sc, both = score(d, lay)
        if best is None or sc > best[0]:
            best = (sc, lay); json.dump(lay, open(f"schedule_d{d}_best.json", "w"))
        print(f"trial {t}: score={sc} {both} best={best[0]} ({time.time()-t0:.0f}s)", flush=True)
    print("BEST", best[0])
