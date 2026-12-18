"""Stim check of ONE loss-frontier entry, by the dummy-qubit encoding of a 0-or-2
toggle pair. Witness: d=5 schedule A, X-memory, lost Z-ancilla of face {15,16,17,18}
in round 0. Gate order 18@1, 16@2, 17@3, 15@5.

A lost ancilla of the memory's fault type contributes a 0-or-2 toggle pair: a Z on
that ancilla at two of its slots, which propagates Z onto the data qubits whose gates
lie between them (CX(control=data, target=ancilla) sends Z_target to Z_control Z_target).
A noiseless dummy qubit prepared in |0> with ONE X_ERROR, coupled to the ancilla by CZ
at the two slots, injects both toggles at their exact times for the cost of one
mechanism. The dummy is never measured, so it enters no detector.

In the X-memory the detecting checks are the X-checks, so this Z-ancilla's masked
readout appears in no detector and no detector has to be removed.
"""
import os
_HERE = os.path.dirname(os.path.abspath(__file__))
import json, sys, stim
sys.path.insert(0, _HERE)
from cc_geom import color_code
data, faces, dc, fc = color_code(5)
N = len(data); F = len(faces)
FACE = [i for i, f in enumerate(faces) if sorted(f) == [15, 16, 17, 18]][0]

def build(layers, toggle_slots=None, lost_face=None):
    """toggle_slots: the two gate positions (0-based, within the lost ancilla's order)
    after which a toggle is inserted, in round 0."""
    c = stim.Circuit()
    d_ = list(range(N))
    xanc = {f: N + f for f in range(F)}
    zanc = {f: N + F + f for f in range(F)}
    dummy = N + 2 * F
    c.append('RX', d_)
    c.append('Z_ERROR', d_, 0.001)
    if toggle_slots is not None:
        c.append('R', [dummy])
        c.append('X_ERROR', [dummy], 0.001)      # the single mechanism
    # the lost ancilla's gate order: positions in the schedule
    order = []
    for l, L in enumerate(layers):
        for (k, f, q) in L:
            if k == 'Z' and f == lost_face:
                order.append((l, q))
    order.sort()
    for rnd in range(2):
        c.append('RX', [xanc[f] for f in range(F)])
        c.append('R', [zanc[f] for f in range(F)])
        c.append('Z_ERROR', [xanc[f] for f in range(F)], 0.001)
        c.append('X_ERROR', [zanc[f] for f in range(F)], 0.001)
        for l, L in enumerate(layers):
            pairs = []
            for (k, f, q) in L:
                pairs += [xanc[f], q] if k == 'X' else [q, zanc[f]]
            c.append('CX', pairs)
            c.append('DEPOLARIZE2', pairs, 0.001)
            if rnd == 0 and toggle_slots is not None:
                for pos in toggle_slots:
                    if order[pos][0] == l:
                        c.append('CZ', [dummy, zanc[lost_face]])
        c.append('MX', [xanc[f] for f in range(F)], 0.001)
        c.append('M', [zanc[f] for f in range(F)], 0.001)
        base = -2 * F
        rec = [base + i for i in range(F)]
        if rnd == 0:
            for i in range(F):
                c.append('DETECTOR', [stim.target_rec(rec[i])])
        else:
            for i in range(F):
                c.append('DETECTOR', [stim.target_rec(rec[i]), stim.target_rec(rec[i] - 2 * F)])
    c.append('MX', d_, 0.001)
    total = 4 * F + N
    for f in range(F):
        t = [stim.target_rec(-N + q) for q in faces[f]]
        t.append(stim.target_rec((2 * F + f) - total))
        c.append('DETECTOR', t)
    c.append('OBSERVABLE_INCLUDE', [stim.target_rec(-N + q) for q in range(N)], 0)
    return c, order

def dist(c):
    try:
        return len(c.search_for_undetectable_logical_errors(
            dont_explore_detection_event_sets_with_size_above=6,
            dont_explore_edges_with_degree_above=6,
            dont_explore_edges_increasing_symptom_degree=False))
    except ValueError as e:
        return 'none (%s)' % str(e)[:50]

layers = json.load(open(os.path.join(_HERE, 'schedule_d5.json')))
c0, order = build(layers, None, FACE)
print('lost ancilla gate order (layer, qubit):', order)
print('loss-free X-memory distance:', dist(c0))
best = None
import itertools
for pair in itertools.combinations(range(4), 2):
    c, _ = build(layers, pair, FACE)
    w = dist(c)
    print('toggle slots', pair, '-> stim distance', w, flush=True)
    if isinstance(w, int) and (best is None or w < best): best = w
print('MINIMUM over toggle pairs:', best, ' => D_env(1) <=', (best - 1) if best else None)
