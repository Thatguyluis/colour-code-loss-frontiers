"""Validate d3_all.evaluate against framemodel.propagate on random insertion sets (Z-memory)."""
import sys, json, numpy as np
from d3_all import evaluate, faces, F, n, d, D
from cc_schedsearch import find_schedule_random
from cc_circuit import CCCircuit
from framemodel import FrameModel, propagate
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
N = int(sys.argv[2]) if len(sys.argv) > 2 else 20
mism = 0; pos = 0; tot = 0
for s in range(N):
    layers = find_schedule_random(d, D, rng, time_limit=2)
    c = CCCircuit(d, layers=layers); fm = FrameModel(c, 2)
    lay = {}
    for l, L in enumerate(layers):
        for (k, f, q) in L: lay[(k, f, q)] = l
    # op index of each CX (round r, layer l, qubit q) and of measurements
    cx_after = {}; mz_pos = {}; zmeas_pos = {}
    for idx, op in enumerate(fm.ops):
        pass
    # rebuild indices by walking ops in the same order as build_ops
    idx = 0; ops = fm.ops
    rlayer = {}
    # find positions: CX ops carry (a, q) or (q, a); recover (r, l, q) by order of appearance
    cnt = 0; r = 0
    seq = []
    for i, op in enumerate(ops):
        if op[0] == 'CX': seq.append(i)
    # the CX ops appear round by round, layer by layer, in layer-list order
    k = 0
    for rr in range(2):
        for l, L in enumerate(layers):
            for (kind, f, q) in L:
                cx_after[(rr, l, q)] = seq[k] + 1; k += 1
    for i, op in enumerate(ops):
        if op[0] == 'MZ' and op[2][0] == 'D': mz_pos[op[2][1]] = i
        if op[0] == 'MZ' and op[2][0] == 'Z': zmeas_pos[(op[2][1], op[2][2])] = i
    def fm_eval(ins, flips):
        inserts = []
        for (q, t) in ins:
            if t < 0: inserts.append((0, q))
            elif t > 20: inserts.append((mz_pos[q], q))
            else:
                rr = int(t // 6); l = int(t - rr * 6 - 0.5); inserts.append((cx_after[(rr, l, q)], q))
        for (g, rr) in flips:
            inserts.append((zmeas_pos[(g, rr)], c.anc_of('Z', g)))
        rec = propagate(c, ops, inserts)
        silent = True
        for (dl, keys) in fm.dets:
            v = 0
            for kk in keys: v ^= rec[kk]
            if v: silent = False
        logical = sum(rec[('D', q)] for q in c.logicalX) % 2 == 1   # overlap of final X frame with the logical support
        return silent and logical
    for trial in range(400):
        from d3_all import lines
        m = rng.integers(1, 5)
        ins = []
        qs = [int(rng.integers(0, n)) for _ in range(m)]
        if rng.random() < 0.6:
            Lq = list(lines[int(rng.integers(0, 7))]); qs = Lq + ([int(rng.integers(0, n))] if rng.random() < 0.3 else [])
        for q in qs:
            kind = rng.integers(0, 3)
            if kind == 0: t = -1.0
            elif kind == 1: t = 50.0
            else:
                rr = int(rng.integers(0, 2)); gates = [l for (k, f, qq), l in lay.items() if qq == q]
                t = rr * 6 + int(rng.choice(gates)) + 0.5
            ins.append((q, t))
        flips = set()
        if rng.random() < 0.4: flips.add((int(rng.integers(0, F)), int(rng.integers(0, 2))))
        a = evaluate(lay, 'Z', ins, flips); b = fm_eval(ins, flips)
        tot += 1; pos += b
        if a != b:
            mism += 1
            if mism <= 5: print("MISMATCH", a, b, ins, flips)
print("schedules", N, "cases", tot, "positives", pos, "mismatches", mism)
