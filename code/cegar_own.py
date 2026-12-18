"""CEGAR schedule search WITH the own-face splitting heuristic (every suffix of length 2..w-2 of every ancilla
order is seen an odd number of times by the same face's opposite-type check): a sufficient condition at d = 3 for the
face detector to fire on any single-ancilla hook, used here as a search bias at d = 5.
Original docstring: CEGAR schedule search: CP-SAT depth-D schedule with the commutation condition; each exact envelope witness of
weight < target yields a 'no-good' on the hook suffixes it uses (a fault on an ancilla after its gate at layer li
propagates to the data gated at later layers = suffix set); the no-good forbids that combination of suffixes
from recurring.  Terminates with a schedule of circuit distance >= target in both bases, or with CP-SAT
infeasibility (no depth-D schedule satisfying the accumulated no-goods -> circuit distance < target for ALL
depth-D commuting schedules, since every no-good is implied by 'distance >= target')."""
import sys, json, time, itertools, os
KSET = [int(x) for x in os.environ.get("KSET", "2").split(",")]
import numpy as np
from ortools.sat.python import cp_model
from cc_geom import color_code
from cc_circuit import CCCircuit
from cc_envelope import EnvFrontier, D_env_mitm

def hooks_of_witness(circ, layers, wit):
    """Return frozenset of (kind, f, suffix tuple) for ancilla faults in the witness."""
    n = circ.n; hooks = set()
    for lab in wit:
        if lab[0] not in ('F', 'XX'): continue
        q = lab[1]; slot = lab[2]
        if q < n or slot[0] != 'g': continue
        r, li = slot[1], slot[2]
        kind, i = ('X', q - n) if q < n + circ.nX else ('Z', q - n - circ.nX)
        face = circ.xchecks[i] if kind == 'X' else circ.zchecks[i]
        suffix = tuple(sorted(dq for L_idx in range(li + 1, len(layers)) for (k, ii, dq) in layers[L_idx] if k == kind and ii == i))
        if 0 < len(suffix) < len(face): hooks.add((kind, i, suffix))
    return frozenset(hooks)

class Searcher:
    def __init__(self, d, D=6):
        self.d, self.D = d, D
        data, faces, dc, fc = color_code(d); self.n, self.faces = len(data), faces
        self.nogoods = []
    def solve(self, rng, time_limit=20):
        d, D, n, faces = self.d, self.D, self.n, self.faces; F = len(faces)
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
        # suffix indicator cache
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
        for ng in self.nogoods:
            m.AddBoolOr([suffix_var(*h).Not() for h in ng])
        # own-face splitting: b_q = [x_q < z_q] on face f; for every subset S of size 2..w-2 and both ancilla kinds,
        # if S is a suffix of that ancilla's order then the opposite check of the same face sees an odd number of S.
        for f in range(F):
            w = len(faces[f])
            bq = {}
            for q in faces[f]:
                b = m.NewBoolVar(""); m.Add(L[('X', f, q)] < L[('Z', f, q)]).OnlyEnforceIf(b); m.Add(L[('X', f, q)] > L[('Z', f, q)]).OnlyEnforceIf(b.Not()); bq[q] = b
            for k in KSET:
                for S in itertools.combinations(sorted(faces[f]), k):
                    for kind in ('X', 'Z'):
                        p = suffix_var(kind, f, tuple(S))
                        # X-hook seen iff x_q < z_q (b_q); Z-hook seen iff z_q < x_q (not b_q)
                        terms = [bq[q] for q in S] if kind == 'X' else [bq[q].Not() for q in S]
                        hv = m.NewIntVar(0, k, ""); m.Add(sum(terms) == 2 * hv + 1).OnlyEnforceIf(p)
        m.Maximize(sum(int(rng.integers(-5, 6)) * v for v in L.values()))
        solver = cp_model.CpSolver(); solver.parameters.max_time_in_seconds = time_limit; solver.parameters.num_workers = 1
        solver.parameters.random_seed = int(rng.integers(1 << 30))
        st = solver.Solve(m)
        if st == cp_model.INFEASIBLE: return 'INFEASIBLE'
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE): return None
        layers = [[] for _ in range(D)]
        for (k, f, q), v in L.items(): layers[solver.Value(v)].append((k, f, q))
        return layers

if __name__ == "__main__":
    d, target, iters, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    D = int(sys.argv[5]) if len(sys.argv) > 5 else 6
    rng = np.random.default_rng(seed); S = Searcher(d, D); t0 = time.time(); best = None
    for it in range(iters):
        lay = S.solve(rng)
        if lay == 'INFEASIBLE': print("INFEASIBLE: no depth-%d schedule avoids the %d no-goods" % (D, len(S.nogoods)), flush=True); break
        if lay is None: print("timeout", flush=True); continue
        c = CCCircuit(d, layers=lay); sc = []; new = 0
        for b in ('Z', 'X'):
            w, wit = D_env_mitm(EnvFrontier(c, 2, b), (), wmax=min(target - 1, 5))
            if w is None: sc.append(target); continue
            sc.append(w); h = hooks_of_witness(c, lay, wit)
            if not h: print("  witness with no hooks:", wit); continue
            if h not in S.nogoods: S.nogoods.append(h); new += 1
        if best is None or min(sc) > best[0]:
            best = (min(sc), lay); json.dump(lay, open(f"cegar_own_d{d}_D{D}_best.json", "w"))
        print(f"it {it}: D_env(0)={sc} best={best[0]} nogoods={len(S.nogoods)} (+{new}) ({time.time()-t0:.0f}s)", flush=True)
        if min(sc) >= target: print("TARGET REACHED"); break
    json.dump([sorted(map(list, ng)) for ng in S.nogoods], open(f"cegar_own_d{d}_D{D}_nogoods.json", "w"))
