"""Independent Stim check of the loss-free circuit distance of the d=3 colour-code
schedules. Shares NO code with the project: the faces are typed from the paper
(Appendix A), the circuit is built here, and the distance comes from Stim's own
search_for_undetectable_logical_errors.

Conventions (paper, Section 2): data |0> for the Z-memory, X-ancilla |+> with
CX(ancilla->data) measured in X, Z-ancilla |0> with CX(data->ancilla) measured in Z,
two rounds, then transversal Z readout. Detectors: round-0 Z-checks, round-to-round
Z differences, and final Z-checks against the parity of the data readouts.
The X-memory is the dual: swap the face types and the roles.
"""
import os
_HERE = os.path.dirname(os.path.abspath(__file__))
import json, sys
import stim

FACES = [[1, 2, 3, 4], [0, 1, 3, 5], [3, 4, 5, 6]]   # paper, Appendix A
N = 7
LOGICAL = [0, 1, 2, 3, 4, 5, 6]                       # all qubits: a valid Z-logical of the Steane code

def build(layers, basis):
    """layers: list of layers, each a list of [kind, face, qubit]."""
    # In the X-memory the roles of the two check types swap.
    fault_kind = 'X' if basis == 'Z' else 'Z'
    c = stim.Circuit()
    data = list(range(N))
    xanc = {f: N + f for f in range(3)}          # X-check ancillas
    zanc = {f: N + 3 + f for f in range(3)}      # Z-check ancillas
    # data preparation
    if basis == 'Z':
        c.append('R', data)
    else:
        c.append('RX', data)
    c.append('X_ERROR' if basis == 'Z' else 'Z_ERROR', data, 0.001)   # input Pauli = paid fault
    zrec = []     # measurement record indices of the detecting checks, per round
    for rnd in range(2):
        c.append('RX', [xanc[f] for f in range(3)])
        c.append('R', [zanc[f] for f in range(3)])
        c.append('Z_ERROR', [xanc[f] for f in range(3)], 0.001)   # prep flip on |+>
        c.append('X_ERROR', [zanc[f] for f in range(3)], 0.001)   # prep flip on |0>
        for L in layers:
            pairs = []
            for (k, f, q) in L:
                if k == 'X':
                    pairs += [xanc[f], q]       # CX(ancilla -> data)
                else:
                    pairs += [q, zanc[f]]       # CX(data -> ancilla)
            c.append('CX', pairs)
            c.append('DEPOLARIZE2', pairs, 0.001)
        c.append('MX', [xanc[f] for f in range(3)], 0.001)
        c.append('M', [zanc[f] for f in range(3)], 0.001)
        # detecting checks are the ones of the memory's own type:
        # Z-memory -> Z-checks (measured last, offsets -3,-2,-1)
        # X-memory -> X-checks (measured first, offsets -6,-5,-4)
        base = -3 if basis == 'Z' else -6
        rec = [base + i for i in range(3)]
        zrec.append(rec)
        if rnd == 0:
            for i in range(3):
                c.append('DETECTOR', [stim.target_rec(rec[i])])
        else:
            for i in range(3):
                c.append('DETECTOR', [stim.target_rec(rec[i]), stim.target_rec(rec[i] - 6)])
    # final transversal readout
    if basis == 'Z':
        c.append('M', data, 0.001)
    else:
        c.append('MX', data, 0.001)
    for f in range(3):
        targets = [stim.target_rec(-N + q) for q in FACES[f]]
        # last round's own-type check: Z-memory -> M at indices 9..11 of 19 (offset f-10);
        # X-memory -> MX at indices 6..8 of 19 (offset f-13)
        targets.append(stim.target_rec((-10 if basis == 'Z' else -13) + f))
        c.append('DETECTOR', targets)
    c.append('OBSERVABLE_INCLUDE', [stim.target_rec(-N + q) for q in LOGICAL], 0)
    return c

def distance(c):
    try:
        err = c.search_for_undetectable_logical_errors(
            dont_explore_detection_event_sets_with_size_above=4,
            dont_explore_edges_with_degree_above=4,
            dont_explore_edges_increasing_symptom_degree=False)
        return len(err)
    except ValueError as e:
        return 'none found (%s)' % str(e)[:60]

if __name__ == '__main__':
    for name, path in [('C3-A', 'schedule_d3.json'),
                       ('C3-B', 'schedule_d3_dcirc3.json'),
                       ('C3-C', 'schedule_d3_C.json')]:
        layers = json.load(open(os.path.join(_HERE, path)))
        for basis in ('Z', 'X'):
            c = build(layers, basis)
            print(name, basis, 'stim distance =', distance(c), flush=True)
