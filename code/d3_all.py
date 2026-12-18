"""Exhaustive check of D_env(0) <= 2 for every valid depth-6 two-ancilla schedule of the d=3 colour code, both
memories. Fast exact checker for the two weight-2 patterns that can give an odd-weight data operator: (A) a length-2
suffix hook of one ancilla + one single data error (with optional readout-flip twist); (B) a length-2 suffix hook of
one ancilla + a length-3 suffix hook of another ancilla of the same kind (weight 5 or 3). Validated
against the MITM solver on random schedules (mode 'validate'); mode 'all' enumerates all CP-SAT solutions."""
import sys, time, json, itertools, os
import numpy as np
from ortools.sat.python import cp_model
from cc_geom import color_code

d = 3; D = 6
data, faces, dc, fc = color_code(d); n, F = len(data), len(faces)
faceset = [set(f) for f in faces]
# weight-3 logicals = lines: all 3-subsets with even overlap with every face
lines = [set(s) for s in itertools.combinations(range(n), 3) if all(len(set(s) & f) % 2 == 0 for f in faceset)]
assert len(lines) == 7, lines
def third(a, b):
    for L in lines:
        if a in L and b in L: return (L - {a, b}).pop()
    raise ValueError

def evaluate(lay, C, ins, flips):
    """ins: list of (q, time) single-qubit fault-type errors; flips: set of (face, round) check readout flips.
    Returns (all detectors zero, logical flipped)."""
    def err_at(q, t):  # error on q present just before time t
        return sum(1 for (qq, tt) in ins if qq == q and tt < t) % 2
    final_par = {q: err_at(q, 100) for q in range(n)}
    logical = sum(final_par.values()) % 2 == 1
    silent = True
    for g in range(F):
        par = []
        for r in (0, 1):
            par.append(sum(err_at(q, r * 6 + lay[(C, g, q)]) for q in faces[g]) % 2)
        fin = sum(final_par[q] for q in faces[g]) % 2
        fl0 = 1 if (g, 0) in flips else 0; fl1 = 1 if (g, 1) in flips else 0
        d0 = (par[0] + fl0) % 2
        d1 = (par[0] + fl0 + par[1] + fl1) % 2
        d2 = (par[1] + fl1 + fin) % 2
        if d0 or d1 or d2: silent = False
    return silent and logical

def has_w2(layers, basis):
    """layers: list over layer index of (kind, face, qubit). basis 'Z': X-type faults, X-ancilla hooks,
    Z-check detectors. basis 'X': dual (swap kinds)."""
    H = 'X' if basis == 'Z' else 'Z'   # hook ancilla kind (its errors are of the memory's fault type)
    C = 'Z' if basis == 'Z' else 'X'   # check kind whose outcomes are detectors
    # gate layer of each (kind, face, qubit)
    lay = {}
    for l, L in enumerate(layers):
        for (k, f, q) in L: lay[(k, f, q)] = l
    order = {}
    for k in (H, C):
        for f in range(F):
            order[(k, f)] = sorted(faces[f], key=lambda q: lay[(k, f, q)])
    # global time: round r layer l -> r*6 + l ; insertion after gate: +0.5 ; input -1 ; final readout 12
    def detectors_silent_and_logical(ins, flips):
        return evaluate(lay, C, ins, flips)
    for f in range(F):
        o = order[(H, f)]; c, dd = o[2], o[3]; e = third(c, dd)
        for r in (0, 1):
            hook = [(c, r * 6 + lay[(H, f, c)] + 0.5), (dd, r * 6 + lay[(H, f, dd)] + 0.5)]
            # single error on e: input, final readout flip, or after any gate on e in either round (+ optional twist)
            opts = [((e, -1.0), None), ((e, 50.0), None)]
            for (k, g, q), l in lay.items():
                if q != e: continue
                for rr in (0, 1):
                    opts.append(((e, rr * 6 + l + 0.5), None))
                    if k == C: opts.append(((e, rr * 6 + l + 0.5), (g, rr)))
            for (ins_e, tw) in opts:
                flips = {tw} if tw else set()
                if detectors_silent_and_logical(hook + [ins_e], flips): return True
            # pattern B: length-2 suffix of f (above) + length-3 suffix of another ancilla g of the same kind
            for g in range(F):
                if g == f: continue
                og = order[(H, g)]
                for r2 in (0, 1):
                    hook3 = [(q, r2 * 6 + lay[(H, g, q)] + 0.5) for q in og[1:]]
                    if detectors_silent_and_logical(hook + hook3, set()): return True
    return False

def build_model():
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
    return m, L

def to_layers(vals):
    layers = [[] for _ in range(D)]
    for key, v in vals.items(): layers[v].append(key)
    return layers

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "validate":
        from cc_schedsearch import find_schedule_random, score
        rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 0)
        N = int(sys.argv[3]) if len(sys.argv) > 3 else 300
        bad = 0; t0 = time.time(); seen = set()
        for i in range(N):
            lay = find_schedule_random(d, D, rng, time_limit=2)
            key = json.dumps(sorted(sorted(map(list, L)) for L in lay))
            if key in seen: continue
            seen.add(key)
            sc, both = score(d, lay, wmax=2)
            fast = [has_w2(lay, 'Z'), has_w2(lay, 'X')]
            ref = [both[0] <= 2, both[1] <= 2]
            if fast != ref:
                bad += 1; print("MISMATCH", both, fast, json.dumps(lay), flush=True)
            if i % 50 == 0: print(f"{i} checked, {len(seen)} distinct, mismatches {bad}, ref {both} ({time.time()-t0:.0f}s)", flush=True)
        print("DONE", len(seen), "distinct, mismatches", bad)
    elif mode == "all":
        m, L = build_model()
        part = os.environ.get("D3PART")   # e.g. "0,1,2" : restrict the layer of X-ancilla 0 on qubit 1 to these values
        if part:
            vals = [int(x) for x in part.split(",")]
            m.AddAllowedAssignments([L[('X', 0, 1)]], [[v] for v in vals])
        class CB(cp_model.CpSolverSolutionCallback):
            def __init__(s): super().__init__(); s.k = 0; s.ce = 0; s.z3 = 0; s.x3 = 0; s.t0 = time.time(); s.ex = None; s.out = open(os.environ.get("D3OUT", "d3_dcirc3_schedules.jsonl"), "w")
            def on_solution_callback(s):
                s.k += 1
                vals = {key: s.Value(v) for key, v in L.items()}
                lay = to_layers(vals)
                okZ = has_w2(lay, 'Z'); okX = has_w2(lay, 'X')
                if not okZ: s.z3 += 1
                if not okX: s.x3 += 1
                if not (okZ or okX):
                    s.ce += 1; s.out.write(json.dumps(lay) + "\n")
                    if s.ce <= 3: print("example both >= 3:", json.dumps(lay), flush=True)
                elif s.ex is None and not okZ: s.ex = lay; print("example Z>=3:", json.dumps(lay), flush=True)
                if s.k % 200000 == 0: print(s.k, "schedules; Z>=3:", s.z3, "X>=3:", s.x3, "both:", s.ce, f"{time.time()-s.t0:.0f}s", flush=True)
        solver = cp_model.CpSolver(); solver.parameters.enumerate_all_solutions = True; solver.parameters.num_workers = 1
        solver.parameters.max_time_in_seconds = float(sys.argv[2]) if len(sys.argv) > 2 else 36000
        cb = CB(); st = solver.Solve(m, cb); cb.out.close()
        print("STATUS", solver.StatusName(st), "total", cb.k, "Z>=3:", cb.z3, "X>=3:", cb.x3, "both>=3:", cb.ce, flush=True)
