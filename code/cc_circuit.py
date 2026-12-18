"""Syndrome-extraction circuits for CSS codes with one ancilla per check.

CSSCircuit(n, xchecks, zchecks, layers): X check i uses ancilla n+i (prepared |+>, CX(anc -> data), measured MX);
Z check j uses ancilla n+nX+j (prepared |0>, CX(data -> anc), measured M).
layers: list of layers; a layer is a list of gates ('X', i, q) or ('Z', j, q).
Colour code: CCCircuit(d) (faces are both X and Z checks; schedule from schedule_d{d}.json).
Rotated surface code: surface_code(d).
"""
import json, os, itertools
import numpy as np
from cc_geom import color_code
from symsim import SymSim, Form

HERE = os.path.dirname(os.path.abspath(__file__))

class CSSCircuit:
    def __init__(self, n, xchecks, zchecks, layers, logicalZ=None, logicalX=None, name="css"):
        self.n = n; self.xchecks = [sorted(c) for c in xchecks]; self.zchecks = [sorted(c) for c in zchecks]
        self.nX = len(xchecks); self.nZ = len(zchecks)
        self.nq = n + self.nX + self.nZ
        self.layers = [[tuple(g) for g in L] for L in layers]
        self.logicalZ = list(logicalZ) if logicalZ is not None else list(range(n))
        self.logicalX = list(logicalX) if logicalX is not None else list(range(n))
        self.name = name
    def xanc(self, i): return self.n + i
    def zanc(self, j): return self.n + self.nX + j
    def anc_of(self, kind, i): return self.xanc(i) if kind == 'X' else self.zanc(i)

    # ---- physical execution with skip-gate loss ----
    def run(self, rounds, losses=(), final_basis='Z', faults=False, fault_filter=None, unknown_logical=True):
        """losses: iterable of (atom, lifetime_round, k): atom lost after its k-th CX of that lifetime
        (k = 0: before any CX).  Data atoms have one lifetime (the whole experiment); k counts CX gates of
        the atom from the start.  Ancilla lifetimes are rounds.
        faults=True registers symbolic Pauli faults (self.fault_vars, self.groups)."""
        n = self.n
        s = SymSim(self.nq)
        self.fault_vars = []; self.groups = []
        lost_now = set()
        def pauli(q, slot, group=None):
            if not faults or q in lost_now: return
            if fault_filter is not None and not fault_filter(slot): return
            vx = s.new_var(); vz = s.new_var()
            self.fault_vars.append(((q,) + slot + ('X',), vx)); self.fault_vars.append(((q,) + slot + ('Z',), vz))
            s.pauli_form(q, Form(0, 1 << vx), Form(0, 1 << vz))
            if group is None: self.groups.append([vx, vz])
            else: group.extend([vx, vz])
        def flip(q, slot, basis):
            if not faults or q in lost_now: return
            if fault_filter is not None and not fault_filter(slot): return
            v = s.new_var(); self.fault_vars.append(((q,) + slot + (basis,), v))
            if basis == 'X': s.pauli_form(q, Form(0, 1 << v), Form())
            else: s.pauli_form(q, Form(), Form(0, 1 << v))
            self.groups.append([v])
        loss_data = {}; loss_anc = {}
        for (a, r, k) in losses:
            if a < n: loss_data[a] = k
            else: loss_anc[(a, r)] = k
        cnt = {a: 0 for a in range(self.nq)}; rec = []
        def maybe_lose(a, r):
            if a < n:
                if a in loss_data and loss_data[a] == cnt[a] and a not in lost_now:
                    s.LOSS(a); lost_now.add(a)
            else:
                if (a, r) in loss_anc and loss_anc[(a, r)] == cnt[a] and a not in lost_now:
                    s.LOSS(a); lost_now.add(a)
        if final_basis == 'X':
            for q in range(n): s.H(q)
        # unknown initial logical state
        if unknown_logical:
            self.lam = s.new_var()
            if final_basis == 'Z':
                for q in self.logicalX: s.pauli_form(q, Form(0, 1 << self.lam), Form())
            else:
                for q in self.logicalZ: s.pauli_form(q, Form(), Form(0, 1 << self.lam))
        else:
            self.lam = None
        for q in range(n):
            maybe_lose(q, 0)
            pauli(q, ('prep', 0))
        ancs = [('X', i) for i in range(self.nX)] + [('Z', j) for j in range(self.nZ)]
        for r in range(rounds):
            for kind, i in ancs:
                a = self.anc_of(kind, i)
                lost_now.discard(a); cnt[a] = 0
                if kind == 'X': s.RX(a)
                else: s.R(a)
                maybe_lose(a, r)
                flip(a, ('prep', r), 'Z' if kind == 'X' else 'X')
            for li, layer in enumerate(self.layers):
                for (kind, i, q) in layer:
                    a = self.anc_of(kind, i)
                    if not (a in lost_now or q in lost_now):
                        if kind == 'X': s.CX(a, q)
                        else: s.CX(q, a)
                    cnt[a] += 1; cnt[q] += 1
                    maybe_lose(a, r); maybe_lose(q, r)
                    g = []; pauli(a, ('g', r, li), g); pauli(q, ('g', r, li), g)
                    if g: self.groups.append(g)
            for kind, i in ancs:
                a = self.anc_of(kind, i)
                flip(a, ('meas', r), 'Z' if kind == 'X' else 'X')
                f = s.MX(a) if kind == 'X' else s.M(a)
                rec.append(((kind, i, r), None if a in lost_now else f))
        final = []
        for q in range(n):
            flip(q, ('meas', rounds), 'X' if final_basis == 'Z' else 'Z')
            fq = s.M(q) if final_basis == 'Z' else s.MX(q)
            final.append(None if q in lost_now else fq)
            rec.append((('D', q), final[-1]))
        return {'rec': rec, 'final': final, 'lost_final': {q for q in range(n) if q in lost_now}, 'sim': s}

    def detectors(self, out, rounds, final_basis='Z'):
        """Z-memory: round-0 Z checks compare with 0; later rounds compare consecutive (both kinds);
        final: Z checks vs parity of final data readouts.  Masked (None) if any constituent is masked."""
        rec = dict(out['rec']); dets = []
        K0 = 'Z' if final_basis == 'Z' else 'X'   # deterministic in round 0 and at the end
        K1 = 'X' if final_basis == 'Z' else 'Z'
        n0 = self.nZ if K0 == 'Z' else self.nX; n1 = self.nX if K0 == 'Z' else self.nZ
        chk0 = self.zchecks if K0 == 'Z' else self.xchecks
        for r in range(rounds):
            for i in range(n0):
                z = rec[(K0, i, r)]
                if r == 0: dets.append(((K0, i, 0), z))
                else:
                    zp = rec[(K0, i, r-1)]
                    dets.append(((K0, i, r), None if (z is None or zp is None) else z ^ zp))
            if r > 0:
                for i in range(n1):
                    x = rec[(K1, i, r)]; xp = rec[(K1, i, r-1)]
                    dets.append(((K1, i, r), None if (x is None or xp is None) else x ^ xp))
        for i in range(n0):
            z = rec[(K0, i, rounds-1)]
            fin = [out['final'][q] for q in chk0[i]]
            if z is None or any(v is None for v in fin): dets.append(((K0 + 'fin', i), None)); continue
            acc = z
            for v in fin: acc = acc ^ v
            dets.append(((K0 + 'fin', i), acc))
        return dets

    def logical_avoiding(self, lost, basis='Z'):
        """A representative of the logical (Z by default) avoiding the lost data atoms, or None."""
        checks = self.zchecks if basis == 'Z' else self.xchecks
        L = self.logicalZ if basis == 'Z' else self.logicalX
        if not lost: return list(L)
        lost = sorted(lost)
        H = np.zeros((len(lost), len(checks)), dtype=np.uint8)
        b = np.zeros(len(lost), dtype=np.uint8)
        Lset = set(L)
        for r, q in enumerate(lost):
            b[r] = 1 if q in Lset else 0
            for j, c in enumerate(checks):
                if q in c: H[r, j] = 1
        sol = gf2_solve(H, b)
        if sol is None: return None
        v = np.zeros(self.n, dtype=np.uint8)
        for q in L: v[q] ^= 1
        for j in range(len(checks)):
            if sol[j]:
                for q in checks[j]: v[q] ^= 1
        assert not any(v[q] for q in lost)
        return [q for q in range(self.n) if v[q]]


def gf2_solve(A, b):
    """One solution x of A x = b over GF(2), or None."""
    A = A.copy() % 2; b = b.copy() % 2
    rows, cols = A.shape
    M = np.concatenate([A, b.reshape(-1, 1)], axis=1); pivcols = []; r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if M[i, c]), None)
        if piv is None: continue
        M[[r, piv]] = M[[piv, r]]
        for i in range(rows):
            if i != r and M[i, c]: M[i] ^= M[r]
        pivcols.append(c); r += 1
        if r == rows: break
    for i in range(r, rows):
        if M[i, -1]: return None
    x = np.zeros(cols, dtype=np.uint8)
    for i, c in enumerate(pivcols): x[c] = M[i, -1]
    return x


class CCCircuit(CSSCircuit):
    def __init__(self, d, schedule_file=None, layers=None):
        data, faces, dc, fc = color_code(d)
        n = len(data)
        if layers is None:
            p = schedule_file or os.environ.get(f"CC_SCHED{d}") or os.path.join(HERE, f"schedule_d{d}.json")
            layers = json.load(open(p))
        super().__init__(n, faces, faces, layers, name=f"cc{d}")
        self.d = d; self.faces = faces; self.F = len(faces); self.dc = dc; self.fc = fc


def surface_code(d):
    """Rotated surface code, Stim's layout (surface_code:rotated_memory_z) and its standard 4-layer schedule."""
    import stim
    c = stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=2)
    coords = c.get_final_qubit_coordinates()
    flat = c.flattened()
    data = None
    for inst in flat:
        if inst.name == 'M': data = sorted(set(t.value for t in inst.targets_copy()))
    anc = sorted(set(coords) - set(data))
    hset = set()
    for inst in flat:
        if inst.name == 'H': hset |= set(t.value for t in inst.targets_copy())
    xanc = [a for a in anc if a in hset]; zanc = [a for a in anc if a not in hset]
    layers = []
    for inst in flat:
        if inst.name == 'CX':
            t = [q.value for q in inst.targets_copy()]
            layer = []
            for a, b in zip(t[::2], t[1::2]):
                if a in xanc: layer.append(('X', xanc.index(a), b))
                elif b in zanc: layer.append(('Z', zanc.index(b), a))
                else: raise ValueError((a, b))
            layers.append(layer)
            if len(layers) == 4: break
    idx = {q: i for i, q in enumerate(data)}
    layers = [[(k, i, idx[q]) for (k, i, q) in L] for L in layers]
    xchecks = [[] for _ in xanc]; zchecks = [[] for _ in zanc]
    for L in layers:
        for (k, i, q) in L:
            (xchecks if k == 'X' else zchecks)[i].append(q)
    def logical_from(basis):
        cz = stim.Circuit.generated(f"surface_code:rotated_memory_{basis}", distance=d, rounds=2)
        fl = cz.flattened(); mt = None; obs = None
        for inst in fl:
            if inst.name in ('M', 'MX'): mt = [t.value for t in inst.targets_copy()]
            if inst.name == 'OBSERVABLE_INCLUDE': obs = [t.value for t in inst.targets_copy()]
        return sorted(idx[mt[len(mt) + k]] for k in obs)
    col = logical_from('z'); row = logical_from('x')
    cc = CSSCircuit(len(data), xchecks, zchecks, layers, logicalZ=col, logicalX=row, name=f"sc{d}")
    cc.d = d; cc.coords = {idx[q]: coords[q] for q in data}
    return cc


def verify_noiseless(circ, rounds=3):
    out = circ.run(rounds, unknown_logical=False)
    dets = circ.detectors(out, rounds)
    nondet = [(lab, f) for lab, f in dets if f is None or not f.is_const() or f.c]
    acc = Form()
    for q in circ.logicalZ: acc = acc ^ out['final'][q]
    return nondet, acc

if __name__ == "__main__":
    for d in (3, 5, 7):
        c = CCCircuit(d)
        nondet, log = verify_noiseless(c)
        print(f"colour d={d}: layers={len(c.layers)}, gates={sum(len(l) for l in c.layers)}, nondet={len(nondet)}, logical={log}")
    for d in (3, 5):
        c = surface_code(d)
        nondet, log = verify_noiseless(c)
        print(f"surface d={d}: n={c.n} X={c.nX} Z={c.nZ} layers={len(c.layers)}, nondet={len(nondet)}, logical={log}, LZ={c.logicalZ}, LX={c.logicalX}")
        # check logicals: Z col commutes with X checks (even overlap), anticommutes with X row at one qubit
        print("   overlaps col with xchecks:", [len(set(c.logicalZ)&set(x))%2 for x in c.xchecks], " col∩row:", len(set(c.logicalZ)&set(c.logicalX)))

def dual(circ):
    """X-memory of `circ` as a Z-memory instance: swap check types (X<->Z), keep gate order.  Z faults propagate
    target->control, which is X propagation on the reversed CX; the layer entries ('X',i,q) become ('Z',i,q)
    with the same data qubit, so the frame model applied to dual(circ) tracks Z-type faults of circ."""
    layers = [[('Z' if k == 'X' else 'X', i, q) for (k, i, q) in L] for L in circ.layers]
    return CSSCircuit(circ.n, circ.zchecks, circ.xchecks, layers, logicalZ=circ.logicalX, logicalX=circ.logicalZ,
                      name=circ.name + "+dual")
