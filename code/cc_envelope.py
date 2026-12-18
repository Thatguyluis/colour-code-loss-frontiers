"""Envelope (tau-free) decodability frontier for a CSSCircuit.

D_env(A) = minimum number of circuit faults Q (DEPOLARIZE2-style counting: any Pauli on the two qubits of
one CX is one fault; preparation flips; readout flips; input data Paulis) such that the loss-free circuit with
  * free (weight-0) X/Z Paulis on every lost DATA atom before each of its CX gates and before its final readout,
  * for every lost X-ancilla lifetime a 'segment hook' (exactly 0 or 2 X toggles on the ancilla among its
    m+1 slots; the difference of two prefix hooks), readout masked,
  * for every lost Z-ancilla lifetime: readout masked,
  * free random-measurement bits and the unknown logical state,
has all visible detectors zero and flips the logical.  (n_l, n_p) correctable in the envelope model iff
2 n_p < min_{|A| = n_l} D_env(A).  The envelope contains the physical skip-gate channel, so this is a
rigorous lower bound on physical correctability.
"""
import itertools, os, sys, time, json
SEGMENT_MODE = os.environ.get('CC_SEG', 'interval')
import numpy as np
from cc_circuit import CSSCircuit, CCCircuit, surface_code
from symsim import SymSim, Form
from ortools.sat.python import cp_model

def run_env(circ, rounds, final_basis='Z'):
    """Loss-free symbolic run with every potential location registered."""
    n = circ.n
    s = SymSim(circ.nq)
    vars_ = []; groups = []
    def pauli(q, kind, slot, group=None):
        vx = s.new_var(); vz = s.new_var()
        vars_.append(((kind, q, slot, 'X'), vx)); vars_.append(((kind, q, slot, 'Z'), vz))
        s.pauli_form(q, Form(0, 1 << vx), Form(0, 1 << vz))
        if kind == 'F':
            if group is None: groups.append([vx, vz])
            else: group.extend([vx, vz])
    def flip(q, slot, basis):
        v = s.new_var(); vars_.append((('F', q, slot, basis), v))
        if basis == 'X': s.pauli_form(q, Form(0, 1 << v), Form())
        else: s.pauli_form(q, Form(), Form(0, 1 << v))
        groups.append([v])
    def toggle(a, r, k, basis='X'):
        v = s.new_var(); vars_.append((('T', a, r, k, basis), v))
        if basis == 'X': s.pauli_form(a, Form(0, 1 << v), Form())
        else: s.pauli_form(a, Form(), Form(0, 1 << v))
    if final_basis == 'X':
        for q in range(n): s.H(q)
    lam = s.new_var()
    if final_basis == 'Z':
        for q in circ.logicalX: s.pauli_form(q, Form(0, 1 << lam), Form())
    else:
        for q in circ.logicalZ: s.pauli_form(q, Form(), Form(0, 1 << lam))
    rec = []; kcnt = {}
    for q in range(n):
        pauli(q, 'F', ('prep', 0)); pauli(q, 'D', ('prep', 0))
    ancs = [('X', i) for i in range(circ.nX)] + [('Z', j) for j in range(circ.nZ)]
    for r in range(rounds):
        for kind, i in ancs:
            a = circ.anc_of(kind, i)
            if kind == 'X': s.RX(a)
            else: s.R(a)
            kcnt[a] = 0
            flip(a, ('prep', r), 'Z' if kind == 'X' else 'X')
            toggle(a, r, 0, 'X' if kind == 'X' else 'Z')
        for li, layer in enumerate(circ.layers):
            for (kind, i, q) in layer:
                a = circ.anc_of(kind, i)
                pauli(q, 'D', ('g', r, li))
                if kind == 'X': s.CX(a, q)
                else: s.CX(q, a)
                kcnt[a] += 1
                g = []; pauli(a, 'F', ('g', r, li), g); pauli(q, 'F', ('g', r, li), g); groups.append(g)
                toggle(a, r, kcnt[a], 'X' if kind == 'X' else 'Z')
        for kind, i in ancs:
            a = circ.anc_of(kind, i)
            flip(a, ('meas', r), 'Z' if kind == 'X' else 'X')
            rec.append(((kind, i, r), s.MX(a) if kind == 'X' else s.M(a)))
    final = []
    for q in range(n):
        flip(q, ('meas', rounds), 'X' if final_basis == 'Z' else 'Z'); pauli(q, 'D', ('meas', rounds))
        fq = s.M(q) if final_basis == 'Z' else s.MX(q)
        final.append(fq); rec.append((('D', q), fq))
    return {'rec': rec, 'final': final, 'sim': s, 'vars': vars_, 'groups': groups, 'lam': lam}


def project_rows(MF, MW, b):
    """Given equations MF f + MW w = b with f free, return (PW, pb) such that the system is solvable in f
    iff PW w = pb.  Returns None if inconsistent regardless of w (cannot happen with free f unless MF rows
    dependent with b)."""
    rows = MF.shape[0]
    # pack rows as ints over [MF | MW | b]
    nf = MF.shape[1]; nw = MW.shape[1]
    packed = []
    for i in range(rows):
        v = 0
        for j in np.nonzero(MF[i])[0]: v |= 1 << int(j)
        for j in np.nonzero(MW[i])[0]: v |= 1 << (nf + int(j))
        if b[i]: v |= 1 << (nf + nw)
        packed.append(v)
    # eliminate the f-part: rows whose f-part is zero after elimination form the projected system
    maskF = (1 << nf) - 1
    pivots = {}   # bit -> row value
    out = []
    for v in packed:
        # reduce f-part by existing pivots
        f = v & maskF
        while f:
            hb = f.bit_length() - 1
            if hb in pivots: v ^= pivots[hb]; f = v & maskF
            else: pivots[hb] = v; break
        else:
            out.append(v)
    PW = np.zeros((len(out), nw), dtype=np.uint8); pb = np.zeros(len(out), dtype=np.uint8)
    for i, v in enumerate(out):
        wpart = (v >> nf) & ((1 << nw) - 1)
        j = 0
        while wpart:
            if wpart & 1: PW[i, j] = 1
            wpart >>= 1; j += 1
        pb[i] = (v >> (nf + nw)) & 1
    return PW, pb


def rows_from_forms(forms, nvars):
    A = np.zeros((len(forms), nvars), dtype=np.uint8)
    for i, f in enumerate(forms):
        m = f.m; j = 0
        while m:
            if m & 1: A[i, j] = 1
            m >>= 1; j += 1
    return A


class EnvFrontier:
    def __init__(self, circ, rounds, final_basis='Z'):
        self.c = circ; self.rounds = rounds; self.n = circ.n; self.basis = final_basis
        out = run_env(circ, rounds, final_basis); self.out = out
        dets = circ.detectors(out, rounds, final_basis)
        self.det_labels = [lab for lab, f in dets]; self.det_forms = [f for lab, f in dets]
        self.final = out['final']; self.nv = out['sim'].nvars
        self.vars = out['vars']; self.groups = out['groups']; self.lam = out['lam']
        self.data_free = {}; self.anc_toggles = {}
        for lab, v in self.vars:
            if lab[0] == 'D': self.data_free.setdefault(lab[1], []).append(v)
            if lab[0] == 'T': self.anc_toggles.setdefault((lab[1], lab[2]), []).append(v)
        self.lifetimes = [(a, -1) for a in range(self.n)] + \
                         [(circ.xanc(i), r) for r in range(rounds) for i in range(circ.nX)] + \
                         [(circ.zanc(j), r) for r in range(rounds) for j in range(circ.nZ)]
        self.A_det = rows_from_forms(self.det_forms, self.nv)
        self.A_fin = rows_from_forms(self.final, self.nv)
        self.A_lam = np.zeros(self.nv, dtype=np.uint8); self.A_lam[self.lam] = 1

    def masked(self, A):
        lost_anc = {(a, r) for (a, r) in A if a >= self.n}
        lost_data = {a for (a, r) in A if a < self.n}
        K0 = 'Z' if self.basis == 'Z' else 'X'
        chk0 = self.c.zchecks if K0 == 'Z' else self.c.xchecks
        det_ok = []
        for lab in self.det_labels:
            if lab[0] in ('X', 'Z'):
                kind, i, r = lab; a = self.c.anc_of(kind, i)
                ok = (a, r) not in lost_anc and (r == 0 or (a, r-1) not in lost_anc)
            else:
                i = lab[1]; a = self.c.anc_of(K0, i)
                ok = (a, self.rounds-1) not in lost_anc and not any(q in lost_data for q in chk0[i])
            det_ok.append(ok)
        fin_ok = [q not in lost_data for q in range(self.n)]
        sup = self.c.logical_avoiding(lost_data, self.basis)
        return det_ok, fin_ok, sup

    def D_env(self, A, ub=None, time_limit=300):
        det_ok, fin_ok, sup = self.masked(A)
        if sup is None: return 0, 'final-erasure'
        rows = [self.A_det[i] for i in range(len(det_ok)) if det_ok[i]] + [self.A_fin[q] for q in range(self.n) if fin_ok[q]]
        lrow = self.A_lam.copy()
        for q in sup: lrow ^= self.A_fin[q]
        free0 = {self.lam}
        for (a, r) in A:
            if a < self.n: free0 |= set(self.data_free[a])
        toggles = {k: self.anc_toggles[k] for k in A if k in self.anc_toggles}
        tog_vars = set(v for vs in toggles.values() for v in vs)
        fault_vars = set(v for g in self.groups for v in g)
        # free columns: random measurement bits (not fault, not toggle, not D) + lam + D-free of lost atoms
        kinds = {v: lab[0] for lab, v in self.vars}
        W = sorted(fault_vars | tog_vars)                     # weight / constrained variables
        Fcols = [j for j in range(self.nv) if j not in fault_vars and j not in tog_vars and (kinds.get(j) != 'D' or j in free0) and (kinds.get(j) != 'T')]
        # D vars of non-lost atoms are forced 0 -> drop; T vars of non-lost ancillas forced 0 -> drop (not in W, not free)
        M = np.array(rows + [lrow], dtype=np.uint8)
        # projection: left null space of M[:, Fcols]
        proj = project_rows(M[:, Fcols], M[:, W], np.array([0]*len(rows) + [1], dtype=np.uint8))
        if proj is None: return None, None
        PW, pb = proj   # equations PW w = pb on the W variables
        def build(k):
            m = cp_model.CpModel()
            x = {j: m.NewBoolVar(f"x{j}") for j in W}
            for kk, vs in toggles.items():
                t = m.NewBoolVar(f"t{kk}"); m.Add(sum(x[v] for v in vs) == 2*t)
            for i in range(PW.shape[0]):
                idx = np.nonzero(PW[i])[0]
                if len(idx) == 0:
                    if pb[i]: return None, None
                    continue
                sv = m.NewIntVar(0, len(idx)//2 + 1, f"s{i}"); m.Add(sum(x[W[j]] for j in idx) == 2*sv + int(pb[i]))
            gind = []
            for gi, g in enumerate(self.groups):
                if len(g) == 1: gind.append(x[g[0]]); continue
                f = m.NewBoolVar(f"g{gi}")
                for v in g: m.Add(x[v] <= f)
                gind.append(f)
            m.Add(sum(gind) <= k)
            return m, x
        kmax = ub if ub is not None else len(self.groups)
        solver = cp_model.CpSolver(); solver.parameters.num_workers = 2; solver.parameters.max_time_in_seconds = time_limit
        for k in range(0, kmax + 1):
            m, x = build(k)
            if m is None: return None, None
            st = solver.Solve(m)
            if st == cp_model.INFEASIBLE: continue
            if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                return k, [lab for lab, v in self.vars if v in x and solver.Value(x[v])]
            raise RuntimeError("timeout")
        return None, None

    def frontier(self, max_nl, verbose=True, start=0, lifetimes=None):
        res = {}
        lts = lifetimes if lifetimes is not None else self.lifetimes
        for nl in range(start, max_nl + 1):
            t0 = time.time(); best = None; cnt = 0
            for A in itertools.combinations(lts, nl):
                cnt += 1
                w, wit = self.D_env(A, ub=(None if best is None else best[0] - 1))
                if w is not None and (best is None or w < best[0]):
                    best = (w, A, wit)
                    if w == 0: break
            res[nl] = best
            if verbose: print(f"{self.c.name} rounds={self.rounds} n_l={nl}: D_env = {best[0] if best else None} over {cnt} lost-sets ({time.time()-t0:.1f}s)  witness {best[1] if best else ''}", flush=True)
            if best and best[0] == 0: break
        return res

if __name__ == "__main__":
    kind = sys.argv[1]; d = int(sys.argv[2]); rounds = int(sys.argv[3]); mk = int(sys.argv[4])
    circ = CCCircuit(d) if kind == 'cc' else surface_code(d)
    ef = EnvFrontier(circ, rounds)
    print(circ.name, "vars", ef.nv, "lifetimes", len(ef.lifetimes), flush=True)
    ef.frontier(mk)


def D_env_global(ef, nl, ub=None, time_limit=3600, workers=2, fixed=None, exclude=None):
    """Single CP-SAT model: choose a lost-set of exactly nl lifetimes (selector variables) and the ambiguity.
    Returns (w, lost_set, witness).  fixed: lifetimes forced lost; exclude: lifetimes forbidden."""
    c = ef.c; n = ef.n; rounds = ef.rounds; basis = ef.basis
    m = cp_model.CpModel()
    sel = {lt: m.NewBoolVar(f"L{lt}") for lt in ef.lifetimes}
    m.Add(sum(sel.values()) == nl)
    if fixed:
        for lt in fixed: m.Add(sel[lt] == 1)
    if exclude:
        for lt in exclude: m.Add(sel[lt] == 0)
    kinds = {v: lab for lab, v in ef.vars}
    x = [m.NewBoolVar(f"x{j}") for j in range(ef.nv)]
    # D vars only if their atom is lost; T toggles only if the ancilla lifetime is lost, and then sum = 0 or 2
    for lab, v in ef.vars:
        if lab[0] == 'D': m.Add(x[v] <= sel[(lab[1], -1)])
    for (a, r), vs in ef.anc_toggles.items():
        t = m.NewBoolVar(f"t{a}_{r}")
        m.Add(sum(x[v] for v in vs) == 2*t)
        m.Add(t <= sel[(a, r)])
    K0 = 'Z' if basis == 'Z' else 'X'
    chk0 = c.zchecks if K0 == 'Z' else c.xchecks
    # detector rows with masking conditions
    def add_row(row, rhs, conds):
        idx = np.nonzero(row)[0]
        if len(idx) == 0:
            if rhs:
                # must be masked: at least one cond true
                if not conds: raise RuntimeError("inconsistent")
                m.AddBoolOr(conds)
            return
        sv = m.NewIntVar(0, len(idx)//2 + 1, "")
        ct = m.Add(sum(x[j] for j in idx) == 2*sv + rhs)
        if conds:
            ok = m.NewBoolVar("")
            m.AddBoolAnd([cnd.Not() for cnd in conds]).OnlyEnforceIf(ok)
            m.AddBoolOr(conds).OnlyEnforceIf(ok.Not())
            ct.OnlyEnforceIf(ok)
    for lab, row in zip(ef.det_labels, ef.A_det):
        if lab[0] in ('X', 'Z'):
            kind, i, r = lab; a = c.anc_of(kind, i)
            conds = [sel[(a, r)]] + ([sel[(a, r-1)]] if r > 0 else [])
        else:
            i = lab[1]; a = c.anc_of(K0, i)
            conds = [sel[(a, rounds-1)]] + [sel[(q, -1)] for q in chk0[i]]
        add_row(row, 0, conds)
    for q in range(n):
        add_row(ef.A_fin[q], 0, [sel[(q, -1)]])
    # logical: representative must avoid lost data atoms -> use the fixed representative plus free choice of
    # Z-check multiples: logical row = lam + sum_{q in L} fin_q + sum_j y_j (sum_{q in check j} fin_q);  masked fin_q
    # rows are themselves free (x arbitrary on masked rows), so any representative works as long as the
    # resulting row only uses unmasked finals.  Simplest: require the chosen representative to avoid lost atoms:
    # y_j free booleans, and for each q lost: (L_q + sum_j y_j [q in check j]) must be even.
    checks = c.zchecks if basis == 'Z' else c.xchecks
    L = c.logicalZ if basis == 'Z' else c.logicalX
    y = [m.NewBoolVar(f"y{j}") for j in range(len(checks))]
    # logical row as a linear combination: we need parity of (lam + sum_q rep_q * fin_q(x)) = 1 where rep_q is
    # itself a function of y -> bilinear.  Encode rep_q as boolean r_q = L_q xor parity(y_j for checks containing q),
    # then term_q = r_q AND fin_q(x) ... fin_q(x) is a parity of x's.  Introduce p_q = parity(fin row q applied to x).
    p = []
    for q in range(n):
        idx = np.nonzero(ef.A_fin[q])[0]
        pq = m.NewBoolVar(f"p{q}")
        sv = m.NewIntVar(0, len(idx)//2 + 1, "")
        m.Add(sum(x[j] for j in idx) == 2*sv + pq)
        p.append(pq)
    rq = []
    for q in range(n):
        js = [j for j, ck in enumerate(checks) if q in ck]
        r_ = m.NewBoolVar(f"r{q}")
        sv = m.NewIntVar(0, len(js)//2 + 1, "")
        m.Add(sum(y[j] for j in js) + (1 if q in L else 0) == 2*sv + r_)
        rq.append(r_)
        # representative must avoid lost atoms
        m.AddImplication(sel[(q, -1)], r_.Not())
    terms = []
    for q in range(n):
        t = m.NewBoolVar(f"tq{q}")
        m.AddMultiplicationEquality(t, [rq[q], p[q]])
        terms.append(t)
    sv = m.NewIntVar(0, n, "")
    m.Add(sum(terms) + x[ef.lam] == 2*sv + 1)
    gind = []
    for gi, g in enumerate(ef.groups):
        if len(g) == 1: gind.append(x[g[0]]); continue
        f = m.NewBoolVar(f"g{gi}")
        for v in g: m.Add(x[v] <= f)
        gind.append(f)
    obj = sum(gind)
    if ub is not None: m.Add(obj <= ub)
    m.Minimize(obj)
    solver = cp_model.CpSolver(); solver.parameters.num_workers = workers; solver.parameters.max_time_in_seconds = time_limit
    st = solver.Solve(m)
    if st == cp_model.INFEASIBLE: return None, None, None
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE): raise RuntimeError("timeout")
    if st == cp_model.FEASIBLE: print("WARNING: feasible, not proven optimal", flush=True)
    w = int(solver.ObjectiveValue())
    lost = tuple(lt for lt in ef.lifetimes if solver.Value(sel[lt]))
    wit = [lab for lab, v in ef.vars if solver.Value(x[v])]
    return w, lost, wit


def global_frontier(circ, rounds, max_nl, **kw):
    ef = EnvFrontier(circ, rounds)
    res = {}
    for nl in range(0, max_nl + 1):
        t0 = time.time()
        w, lost, wit = D_env_global(ef, nl, **kw)
        res[nl] = (w, lost, wit)
        print(f"{circ.name} rounds={rounds} n_l={nl}: D_env = {w}  lost={lost}  ({time.time()-t0:.1f}s)", flush=True)
        if w == 0: break
    return res


# ---------------- exact MITM version (X-type decoupling) ----------------
from mitm import min_weight as _mitm

def D_env_mitm(ef, A, wmax=5):
    """Exact D_env(A) if <= wmax, else None.  Uses CSS decoupling: only X-type variables."""
    det_ok, fin_ok, sup = ef.masked(A)
    if sup is None: return 0, 'final-erasure'
    rows = [ef.A_det[i] for i in range(len(det_ok)) if det_ok[i]] + [ef.A_fin[q] for q in range(ef.n) if fin_ok[q]]
    lrow = ef.A_lam.copy()
    for q in sup: lrow ^= ef.A_fin[q]
    M = np.array(rows + [lrow], dtype=np.uint8)
    b = np.array([0]*len(rows) + [1], dtype=np.uint8)
    labs = {v: lab for lab, v in ef.vars}
    lost_data = {a for (a, r) in A if a < ef.n}
    TY = 'X' if ef.basis == 'Z' else 'Z'          # fault type that matters for this memory basis
    def is_rel_anc(a): return (a < ef.n + ef.c.nX) if TY == 'X' else (a >= ef.n + ef.c.nX)
    lostX = [(a, r) for (a, r) in A if (a, r) in ef.anc_toggles and is_rel_anc(a)]
    free, W, Wgroup = [], [], []
    gid = {}
    for g_i, g in enumerate(ef.groups):
        for v in g: gid[v] = g_i
    for j in range(ef.nv):
        lab = labs.get(j)
        if lab is None: free.append(j); continue                 # random bit / lam
        k = lab[0]
        if k == 'F':
            if lab[-1] == TY: W.append(j); Wgroup.append(gid[j])
        elif k == 'D':
            if lab[-1] == TY and lab[1] in lost_data: free.append(j)
        elif k == 'T':
            if lab[4] == TY and (lab[1], lab[2]) in lostX: W.append(j); Wgroup.append(('T', j))
    free.append(ef.lam) if ef.lam not in free else None
    proj = project_rows(M[:, free], M[:, W], b)
    if proj is None: return None, None
    PW, pb = proj
    # pack columns
    def pack(colvec):
        v = 0
        for i in np.nonzero(colvec)[0]: v |= 1 << int(i)
        return v
    target0 = pack(pb)
    cols = []; groups = []; colinfo = []
    tog_cols = {}   # (anc, r) -> list of (k, packed)
    for jj, j in enumerate(W):
        c = pack(PW[:, jj]); lab = labs[j]
        if lab[0] == 'T':
            tog_cols.setdefault((lab[1], lab[2]), []).append((lab[3], c))
        else:
            cols.append(c); groups.append(Wgroup[jj]); colinfo.append(lab)
    # add XX combos per CX group
    bygroup = {}
    for ci, g in enumerate(groups): bygroup.setdefault(g, []).append(ci)
    for g, cis in list(bygroup.items()):
        if len(cis) == 2:
            cols.append(cols[cis[0]] ^ cols[cis[1]]); groups.append(g); colinfo.append((TY+TY,) + colinfo[cis[0]][1:3])
    # enumerate segment hooks
    best = (None, None)
    seg_opts = []
    for key in lostX:
        opts = [0]
        tl = sorted(tog_cols.get(key, []), key=lambda x: x[0])
        # SEGMENT_MODE 'interval' (default, exact for the two-scenario decodability condition): the difference of two
        # loss realizations (loss after k1 vs k2 gates, each a free prefix kick X_{prefix}) is an interior interval,
        # and the decoder does not know the loss time.  'prefix' (one-scenario view) is NOT a valid decodability
        # model: it would be unsound (found during review); kept only for experiments.
        pairs = itertools.combinations(tl, 2) if SEGMENT_MODE == 'interval' else ((tl[0], x) for x in tl[1:])
        for (k1, c1), (k2, c2) in pairs:
            assert SEGMENT_MODE == 'interval' or k1 == 0
            opts.append(c1 ^ c2)
        seg_opts.append(opts)
    for combo in itertools.product(*seg_opts):
        t = target0
        for h in combo: t ^= h
        w, S = _mitm(cols, groups, t, wmax if best[0] is None else best[0] - 1)
        if w is not None and (best[0] is None or w < best[0]):
            best = (w, [colinfo[i] for i in S])
            if w == 0: break
    return best


def mitm_frontier(circ, rounds, max_nl, wmax=5, lifetimes=None, basis='Z'):
    ef = EnvFrontier(circ, rounds, basis)
    lts = lifetimes if lifetimes is not None else ef.lifetimes
    res = {}
    for nl in range(0, max_nl + 1):
        t0 = time.time(); best = None; cnt = 0
        cur = wmax
        for A in itertools.combinations(lts, nl):
            cnt += 1
            w, wit = D_env_mitm(ef, A, wmax=cur)
            if w is not None and (best is None or w < best[0]):
                best = (w, A, wit); cur = w - 1
                if w == 0: break
            if cur < 0: break
        res[nl] = best
        print(f"{circ.name} rounds={rounds} n_l={nl}: D_env = {best[0] if best else f'>{wmax}'} over {cnt} lost-sets ({time.time()-t0:.1f}s)  {best[1] if best else ''}", flush=True)
        if best and best[0] == 0: break
    return res
