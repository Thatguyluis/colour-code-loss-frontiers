"""Colour-code Mid-SWAP schedules: every check's first CX is in layer 0 on distinct data qubits (a matching of the
2F checks into the n data qubits; one data qubit u stays unpaired).  Two schedules A, B with different unpaired
qubits alternate between rounds; after layer 0 each check's ancilla atom swaps roles with its first data atom."""
import sys, json, random, time
import numpy as np
from ortools.sat.python import cp_model
from cc_geom import color_code
from rolecirc import RoleCircuit, colour_code_rc, verify_noiseless

def find_midswap_schedule(d, D, unpaired, rng, time_limit=6, layer0=False):
    data, faces, dc, fc = color_code(d); n, F = len(data), len(faces)
    m = cp_model.CpModel(); L = {}
    for f in range(F):
        for q in faces[f]:
            L[('X', f, q)] = m.NewIntVar(0, D-1, ""); L[('Z', f, q)] = m.NewIntVar(0, D-1, "")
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
    # each check has a designated first gate (minimal layer); first qubits distinct over checks; u never first
    first = {}
    for f in range(F):
        for k in ('X', 'Z'):
            bs = []
            for q in faces[f]:
                b = m.NewBoolVar(""); first[(k, f, q)] = b; bs.append(b)
                for q2 in faces[f]:
                    if q2 != q: m.Add(L[(k, f, q)] < L[(k, f, q2)]).OnlyEnforceIf(b)
            m.Add(sum(bs) == 1)
    for q in range(n):
        m.Add(sum(first[(k, f, q)] for f in range(F) if q in faces[f] for k in ('X', 'Z')) <= 1)
        if q == unpaired:
            for f in range(F):
                if q in faces[f]:
                    for k in ('X', 'Z'): m.Add(first[(k, f, q)] == 0)
    if layer0:
        for key, b in first.items(): m.Add(L[key] == 0).OnlyEnforceIf(b)
    m.Maximize(sum(int(rng.integers(-5, 6)) * v for v in L.values()))
    solver = cp_model.CpSolver(); solver.parameters.max_time_in_seconds = time_limit; solver.parameters.num_workers = 2
    solver.parameters.random_seed = int(rng.integers(1 << 30))
    st = solver.Solve(m)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE): return None
    layers = [[] for _ in range(D)]
    for (k, f, q), v in L.items(): layers[solver.Value(v)].append((k, f, q))
    return layers

def midswap_colour(layersA, layersB):
    def build(L):
        out = []; seen = set()
        for li, lay in enumerate(L):
            out.append([tuple(g) for g in lay])
            sw = []
            for (k, f, q) in lay:
                if (k, f) not in seen: seen.add((k, f)); sw.append(('SWAP', k, f, q))
            if sw: out.append(sw)
        return out
    A, B = build(layersA), build(layersB)
    def sched(r): return A if r % 2 == 0 else B
    sched.__name__ = "ccmid"
    return sched

def make_rc(d, A, B):
    data, faces, dc, fc = color_code(d); n = len(data)
    rc = RoleCircuit(n, faces, faces, midswap_colour(A, B), list(range(n)), list(range(n)), name=f"cc{d}+ccmid")
    rc.d = d; rc.faces = faces
    return rc

if __name__ == "__main__":
    d = int(sys.argv[1]); trials = int(sys.argv[2]); seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    rng = np.random.default_rng(seed)
    data, faces, dc, fc = color_code(d); n = len(data)
    # corners: data qubits in exactly one face
    corners = [q for q in range(n) if sum(q in f for f in faces) == 1]
    print("corners", corners, flush=True)
    from env_rc import EnvRC
    best = None; t0 = time.time()
    for t in range(trials):
        u0, u1 = corners[0], corners[1]
        A = find_midswap_schedule(d, 6, u0, rng); B = find_midswap_schedule(d, 6, u1, rng)
        if A is None or B is None: print("no schedule", flush=True); continue
        rc = make_rc(d, A, B)
        ok = all(len(verify_noiseless(rc, 4, b)[0]) == 0 for b in ('Z', 'X'))
        if not ok: print("INVALID circuit", flush=True); continue
        sc = []
        for b in ('Z', 'X'):
            ef = EnvRC(rc, 2, b); w, _ = ef.D_env((), wmax=4); sc.append(w if w is not None else 5)
        s = min(sc)
        if best is None or s > best[0]:
            best = (s, A, B); json.dump({'A': A, 'B': B, 'u': [u0, u1]}, open(f"midswap_d{d}_best.json", "w"))
        print(f"trial {t}: D0={sc} best={best[0]} ({time.time()-t0:.0f}s)", flush=True)
    print("BEST", best[0])
