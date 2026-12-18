"""Pauli-frame replica of the envelope model (static circuits, Z-memory; X-memory by duality).
Only X-type frames are tracked (CSS decoupling).  Produces the same D_env values as the symbolic model.
This is the model that the Lean certificate implements; keep it simple and explicit.

Circuit description (static CSSCircuit, R rounds):
  ops: list of operations in order:
    ('RX', a) / ('R', a) prepare ancilla a (clears its X frame)
    ('CX', c, t)
    ('MZ', a, key) measure Z on a: record frame bit of a under key; ('MX', a, key) likewise (X frames do not
       flip an X measurement, so the recorded bit is 0 for X-type faults)
    final ('MZ', q, ('D', q)) for data.
  Fault locations (X-type, weight 1 each):  ('F', q, slot) = X on q at that point.  Groups: one CX -> 3 columns
  (X on c, X on t, both) as one group; prep flip after R of Z-ancilla; readout flip before MZ; input data X.
  Free locations (weight 0): data-loss slots ('D', q, slot) for every data atom; toggles ('T', a, r, k) X on X-anc a
  before its k-th CX in round r; lambda = X on the logical-X support at the start.
Detectors (Z-memory): Z-check round 0 (vs 0), consecutive Z-check differences, X-check differences from round 1
(all-zero for X-type faults: omitted), final Z-check vs parity of final data readouts.  Logical flip = lambda +
parity of final readouts over a Z-logical representative avoiding lost data atoms.
"""
import itertools, sys, time, os
SEGMENT_MODE = os.environ.get('CC_SEG', 'interval')
import numpy as np
from cc_circuit import CCCircuit, surface_code
from cc_envelope import project_rows
from mitm import MITMTable

def build_ops(circ, rounds):
    """Return ops list and location list.  Locations: (kind, qubit, index_in_ops, extra) inserted BEFORE ops[index]."""
    ops = []; locs = []   # locs: (label, position, qubit)
    n = circ.n
    ancs = [('X', i) for i in range(circ.nX)] + [('Z', j) for j in range(circ.nZ)]
    # input data faults and D slots
    for q in range(n):
        locs.append((('F', q, ('prep', 0), 'X'), len(ops), q, 'F'))
        locs.append((('D', q, ('prep', 0), 'X'), len(ops), q, 'D'))
    for r in range(rounds):
        for kind, i in ancs:
            a = circ.anc_of(kind, i)
            ops.append(('RX' if kind == 'X' else 'R', a))
            if kind == 'Z': locs.append((('F', a, ('prep', r), 'X'), len(ops), a, 'F'))
            if kind == 'X': locs.append((('T', a, r, 0, 'X'), len(ops), a, 'T'))
        kcnt = {}
        for li, layer in enumerate(circ.layers):
            for (kind, i, q) in layer:
                a = circ.anc_of(kind, i)
                locs.append((('D', q, ('g', r, li), 'X'), len(ops), q, 'D'))
                ops.append(('CX', a, q) if kind == 'X' else ('CX', q, a))
                kcnt[a] = kcnt.get(a, 0) + 1
                locs.append((('F', a, ('g', r, li), 'X'), len(ops), a, 'G'))   # grouped per CX
                locs.append((('F', q, ('g', r, li), 'X'), len(ops), q, 'G'))
                if kind == 'X': locs.append((('T', a, r, kcnt[a], 'X'), len(ops), a, 'T'))
        for kind, i in ancs:
            a = circ.anc_of(kind, i)
            if kind == 'Z': locs.append((('F', a, ('meas', r), 'X'), len(ops), a, 'F'))
            ops.append(('MX' if kind == 'X' else 'MZ', a, (kind, i, r)))
    for q in range(n):
        locs.append((('F', q, ('meas', rounds), 'X'), len(ops), q, 'F'))
        locs.append((('D', q, ('meas', rounds), 'X'), len(ops), q, 'D'))
        ops.append(('MZ', q, ('D', q)))
    return ops, locs

def propagate(circ, ops, inserts):
    """inserts: list of (position, qubit) X insertions.  Returns dict key -> flip bit for MZ measurements."""
    frame = 0
    ins = {}
    for pos, q in inserts: ins.setdefault(pos, []).append(q)
    rec = {}
    for idx, op in enumerate(ops):
        for q in ins.get(idx, []): frame ^= 1 << q
        if op[0] in ('RX', 'R'): frame &= ~(1 << op[1])
        elif op[0] == 'CX':
            if (frame >> op[1]) & 1: frame ^= 1 << op[2]
        elif op[0] == 'MZ': rec[op[2]] = (frame >> op[1]) & 1
        elif op[0] == 'MX': rec[op[2]] = 0
    for q in ins.get(len(ops), []): pass
    return rec

class FrameModel:
    def __init__(self, circ, rounds):
        self.c = circ; self.rounds = rounds; self.n = circ.n
        self.ops, self.locs = build_ops(circ, rounds)
        # detector definitions (Z-memory): list of (label, list of measurement keys)
        dets = []
        for r in range(rounds):
            for j in range(circ.nZ):
                dets.append((('Z', j, r), [('Z', j, r)] if r == 0 else [('Z', j, r), ('Z', j, r-1)]))
        for j in range(circ.nZ):
            dets.append((('Zfin', j), [('Z', j, rounds-1)] + [('D', q) for q in circ.zchecks[j]]))
        self.dets = dets
        # columns: syndrome bits for each location + logical support contributions
        self.cols = []
        for lab, pos, q, kind in self.locs:
            rec = propagate(circ, self.ops, [(pos, q)])
            bits = 0
            for di, (dl, keys) in enumerate(dets):
                v = 0
                for k in keys: v ^= rec[k]
                if v: bits |= 1 << di
            fin = 0
            for qq in range(self.n):
                if rec[('D', qq)]: fin |= 1 << qq
            self.cols.append((lab, kind, bits, fin))
        # lambda column: X on logicalX support at start
        rec = propagate(circ, self.ops, [(0, q) for q in circ.logicalX])
        self.lam_bits = 0
        for di, (dl, keys) in enumerate(dets):
            v = 0
            for k in keys: v ^= rec[k]
            if v: self.lam_bits |= 1 << di
        self.lam_fin = 0
        for qq in range(self.n):
            if rec[('D', qq)]: self.lam_fin |= 1 << qq
        self.lifetimes = [(a, -1) for a in range(self.n)] + [(circ.xanc(i), r) for r in range(rounds) for i in range(circ.nX)] + \
                         [(circ.zanc(j), r) for r in range(rounds) for j in range(circ.nZ)]

    def D_env(self, A, wmax=5):
        A = set(A)
        lost_data = {a for (a, r) in A if a < self.n}
        lost_anc = {(a, r) for (a, r) in A if a >= self.n}
        sup = self.c.logical_avoiding(lost_data, 'Z')
        if sup is None: return 0, 'final-erasure'
        # masked measurement keys become free columns (merged detectors survive automatically)
        masked_keys = set()
        for (a, r) in lost_anc:
            for j in range(self.c.nZ):
                if self.c.zanc(j) == a: masked_keys.add(('Z', j, r))
        for q in lost_data: masked_keys.add(('D', q))
        keep = [True] * len(self.dets)
        ndet = len(self.dets)
        supmask = 0
        for q in sup: supmask |= 1 << q
        def rowvec(bits, fin):
            # row bits restricted to kept detectors, plus logical bit as highest bit
            v = 0; j = 0
            for di in range(ndet):
                if keep[di]:
                    if (bits >> di) & 1: v |= 1 << j
                    j += 1
            lb = bin(fin & supmask).count('1') & 1
            return v | (lb << j), j
        free_cols = []; W = []; Wg = []; Winfo = []
        seg_lists = []
        gcount = 0; gmap = {}
        lam_v, nrow = rowvec(self.lam_bits, self.lam_fin); lam_v ^= 1 << nrow   # lambda flips the logical bit too
        free_cols.append(lam_v)
        for key in masked_keys:
            v = 0
            for di, (dl, keys) in enumerate(self.dets):
                if key in keys: v ^= 1 << di
            if key[0] == 'D' and key[1] in sup: v |= 1 << nrow   # unknown final readout inside the logical support
            free_cols.append(v)
        tog = {}
        for lab, kind, bits, fin in self.cols:
            v, _ = rowvec(bits, fin)
            if kind == 'D':
                if lab[1] in lost_data: free_cols.append(v)
            elif kind == 'T':
                if (lab[1], lab[2]) in lost_anc: tog.setdefault((lab[1], lab[2]), []).append(v)
            elif kind == 'F':
                W.append(v); Wg.append(('s', len(Wg))); Winfo.append(lab)
            elif kind == 'G':
                key = (lab[2],) + (lab[1] if False else ())
                g = gmap.setdefault((lab[2], lab[1] // 10**9), None)
                W.append(v); Wg.append(('g', lab[2], len(Wg) // 2 if False else 0)); Winfo.append(lab)
        # regroup CX columns: consecutive pairs (anc, data) of the same slot form a group
        groups = []; cols = []; info = []
        i = 0
        while i < len(W):
            if Wg[i][0] == 'g':
                g = len(groups); groups.append(g)
                cols.append(W[i]); info.append(Winfo[i]);
                cols.append(W[i+1]); info.append(Winfo[i+1]); groups.append(g)
                cols.append(W[i] ^ W[i+1]); info.append(('XX',) + Winfo[i][1:3]); groups.append(g)
                i += 2
            else:
                groups.append(len(groups) + 10**6); cols.append(W[i]); info.append(Winfo[i]); i += 1
        # target: logical bit = 1
        target = 1 << nrow
        # project free columns: equations are "sum of chosen columns = target" over rows; free columns can be added
        # arbitrarily -> reduce everything modulo the span of free columns
        basis = {}
        def reduce(v):
            # normal form modulo span(basis): clear EVERY pivot bit (basis kept in RREF, so this is linear)
            for p, b in basis.items():
                if (v >> p) & 1: v ^= b
            return v
        for f in free_cols:
            f = reduce(f)
            if f:
                p = f.bit_length() - 1
                for k in list(basis):          # keep the basis fully reduced (RREF): normal forms are then linear
                    if (basis[k] >> p) & 1: basis[k] ^= f
                basis[p] = f
        rcols = [reduce(v) for v in cols]
        rtarget = reduce(target)
        seg_opts = []
        for key, tv in tog.items():
            pairs = itertools.combinations(tv, 2) if SEGMENT_MODE == 'interval' else ((tv[0], x) for x in tv[1:])
            opts = [0] + [reduce(a ^ b) for a, b in pairs]   # tv is in slot order (slot 0 first)
            seg_opts.append(opts)
        table = MITMTable(rcols, groups)
        best = (None, None)
        for combo in itertools.product(*seg_opts):
            t = rtarget
            for h in combo: t ^= h
            w, S = table.query(t, wmax if best[0] is None else best[0] - 1)
            if w is not None and (best[0] is None or w < best[0]):
                best = (w, [info[i] for i in S])
                if w == 0: break
        return best

    def frontier(self, max_nl, wmax=5):
        res = {}
        for nl in range(max_nl + 1):
            t0 = time.time(); best = None; cur = wmax; cnt = 0
            for A in itertools.combinations(self.lifetimes, nl):
                cnt += 1
                w, wit = self.D_env(A, wmax=cur)
                if w is not None and (best is None or w < best[0]):
                    best = (w, A, wit); cur = w - 1
                    if cur < 0: break
            res[nl] = best
            print(f"[frame] {self.c.name} rounds={self.rounds} n_l={nl}: D_env = {best[0] if best else f'>{wmax}'} over {cnt} ({time.time()-t0:.1f}s) {best[1] if best else ''}", flush=True)
            if best and best[0] == 0: break
        return res

if __name__ == "__main__":
    kind = sys.argv[1]; d = int(sys.argv[2]); rounds = int(sys.argv[3]); mk = int(sys.argv[4])
    circ = CCCircuit(d) if kind == 'cc' else surface_code(d)
    FrameModel(circ, rounds).frontier(mk)
