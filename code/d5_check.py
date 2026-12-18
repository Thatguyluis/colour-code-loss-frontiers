"""Stim check at d=5. The face list is taken from the project's cc_geom (shared),
but the circuit, the detectors and the distance come from this file and from Stim."""
import os
_HERE = os.path.dirname(os.path.abspath(__file__))
import json, sys, stim
sys.path.insert(0, _HERE)
from cc_geom import color_code
data, faces, dc, fc = color_code(5)
N = len(data); F = len(faces)
LOGICAL = list(range(N))

def build(layers, basis):
    c = stim.Circuit()
    d_ = list(range(N))
    xanc = {f: N + f for f in range(F)}
    zanc = {f: N + F + f for f in range(F)}
    c.append('R' if basis == 'Z' else 'RX', d_)
    c.append('X_ERROR' if basis == 'Z' else 'Z_ERROR', d_, 0.001)
    for rnd in range(2):
        c.append('RX', [xanc[f] for f in range(F)])
        c.append('R', [zanc[f] for f in range(F)])
        c.append('Z_ERROR', [xanc[f] for f in range(F)], 0.001)
        c.append('X_ERROR', [zanc[f] for f in range(F)], 0.001)
        for L in layers:
            pairs = []
            for (k, f, q) in L:
                pairs += [xanc[f], q] if k == 'X' else [q, zanc[f]]
            c.append('CX', pairs)
            c.append('DEPOLARIZE2', pairs, 0.001)
        c.append('MX', [xanc[f] for f in range(F)], 0.001)
        c.append('M', [zanc[f] for f in range(F)], 0.001)
        base = -F if basis == 'Z' else -2 * F
        rec = [base + i for i in range(F)]
        if rnd == 0:
            for i in range(F):
                c.append('DETECTOR', [stim.target_rec(rec[i])])
        else:
            for i in range(F):
                c.append('DETECTOR', [stim.target_rec(rec[i]), stim.target_rec(rec[i] - 2 * F)])
    c.append('M' if basis == 'Z' else 'MX', d_, 0.001)
    total = 4 * F + N
    for f in range(F):
        t = [stim.target_rec(-N + q) for q in faces[f]]
        last = (3 * F + f) if basis == 'Z' else (2 * F + f)
        t.append(stim.target_rec(last - total))
        c.append('DETECTOR', t)
    c.append('OBSERVABLE_INCLUDE', [stim.target_rec(-N + q) for q in LOGICAL], 0)
    return c

for name, path in [('A', 'schedule_d5.json'), ('B', 'schedule_d5_n1best.json')]:
    layers = json.load(open(os.path.join(_HERE, path)))
    for basis in ('Z', 'X'):
        c = build(layers, basis)
        try:
            err = c.search_for_undetectable_logical_errors(
                dont_explore_detection_event_sets_with_size_above=6,
                dont_explore_edges_with_degree_above=6,
                dont_explore_edges_increasing_symptom_degree=False)
            print(name, basis, 'stim distance =', len(err), flush=True)
        except ValueError as e:
            print(name, basis, 'ERROR', str(e)[:90], flush=True)
