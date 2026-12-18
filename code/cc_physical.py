"""Exact physical (skip-gate) decodability for a CSSCircuit: for a lost-set A (lifetimes), enumerate time
assignments tau; for each pair (tau, tau') solve  min t  s.t. |P| <= t, |P'| <= t, records equal, logicals
differ.  m_phys(A) = min over pairs; (n_l, n_p) physically correctable iff n_p < m_phys for all |A| = n_l.
Records are affine in free bits (symbolic simulator), faults are symbolic (grouped, DEPOLARIZE2 counting).
"""
import itertools, sys, time
import numpy as np
from cc_circuit import CSSCircuit, CCCircuit, surface_code
from symsim import Form
from cc_envelope import rows_from_forms, project_rows
from ortools.sat.python import cp_model

class Physical:
    def __init__(self, circ, rounds, final_basis='Z'):
        self.c = circ; self.rounds = rounds; self.n = circ.n; self.basis = final_basis
        cnt_data = {a: 0 for a in range(self.n)}; anc_cnt = {}
        for layer in circ.layers:
            for (kind, i, q) in layer:
                a = circ.anc_of(kind, i); anc_cnt[a] = anc_cnt.get(a, 0) + 1; cnt_data[q] += 1
        self.lifetimes = []; self.positions = {}
        for a in range(self.n):
            lt = (a, -1); self.lifetimes.append(lt); self.positions[lt] = list(range(cnt_data[a]*rounds + 1))
        for r in range(rounds):
            for a in sorted(anc_cnt):
                lt = (a, r); self.lifetimes.append(lt); self.positions[lt] = list(range(anc_cnt[a] + 1))
        self.cache = {}

    def run_tau(self, tau, faults=True):
        if tau in self.cache: return self.cache[tau]
        losses = [(lt[0], lt[1] if lt[1] >= 0 else 0, k) for (lt, k) in tau]
        out = self.c.run(self.rounds, losses, final_basis=self.basis, faults=faults)
        dets = self.c.detectors(out, self.rounds, self.basis)
        rec = [f for lab, f in dets] + list(out['final'])
        mask = [f is not None for f in rec]
        sup = self.c.logical_avoiding(out['lost_final'], self.basis)
        if sup is None: R = None
        else:
            lf = Form(0, 1 << self.c.lam)
            for q in sup: lf = lf ^ out['final'][q]
            nv = out['sim'].nvars
            fvars = set(v for g in self.c.groups for v in g)
            R = dict(rec=rec, mask=mask, lf=lf, nv=nv, groups=list(self.c.groups), faults=list(self.c.fault_vars), fvars=fvars)
        self.cache[tau] = R
        return R

    def pair_min_t(self, R1, R2, ub=None, time_limit=120):
        vis = [i for i, m in enumerate(R1['mask']) if m]
        assert R1['mask'] == R2['mask']
        A1 = rows_from_forms([R1['rec'][i] for i in vis] + [R1['lf']], R1['nv'])
        A2 = rows_from_forms([R2['rec'][i] for i in vis] + [R2['lf']], R2['nv'])
        c1 = np.array([R1['rec'][i].c for i in vis] + [R1['lf'].c], dtype=np.uint8)
        c2 = np.array([R2['rec'][i].c for i in vis] + [R2['lf'].c], dtype=np.uint8)
        b = (c1 ^ c2); b[-1] ^= 1
        # variables: side1 (nv1) then side2 (nv2); free = non-fault vars; W = fault vars of both sides
        W1 = sorted(R1['fvars']); W2 = sorted(R2['fvars'])
        F1 = [j for j in range(R1['nv']) if j not in R1['fvars']]; F2 = [j for j in range(R2['nv']) if j not in R2['fvars']]
        MF = np.concatenate([A1[:, F1], A2[:, F2]], axis=1)
        MW = np.concatenate([A1[:, W1], A2[:, W2]], axis=1)
        proj = project_rows(MF, MW, b)
        if proj is None: return None, None
        PW, pb = proj
        m = cp_model.CpModel()
        x1 = {j: m.NewBoolVar(f"a{j}") for j in W1}; x2 = {j: m.NewBoolVar(f"b{j}") for j in W2}
        cols = [('1', j) for j in W1] + [('2', j) for j in W2]
        xs = [x1[j] for j in W1] + [x2[j] for j in W2]
        for i in range(PW.shape[0]):
            idx = np.nonzero(PW[i])[0]
            if len(idx) == 0:
                if pb[i]: return None, None
                continue
            sv = m.NewIntVar(0, len(idx)//2 + 1, ""); m.Add(sum(xs[j] for j in idx) == 2*sv + int(pb[i]))
        def weight(groups, x):
            g_ind = []
            for g in groups:
                if len(g) == 1: g_ind.append(x[g[0]]); continue
                f = m.NewBoolVar("")
                for v in g: m.Add(x[v] <= f)
                g_ind.append(f)
            return sum(g_ind)
        w1 = weight(R1['groups'], x1); w2 = weight(R2['groups'], x2)
        t = m.NewIntVar(0, len(R1['groups']), "t")
        m.Add(w1 <= t); m.Add(w2 <= t)
        if ub is not None: m.Add(t <= ub)
        m.Minimize(t)
        solver = cp_model.CpSolver(); solver.parameters.num_workers = 2; solver.parameters.max_time_in_seconds = time_limit
        st = solver.Solve(m)
        if st == cp_model.INFEASIBLE: return None, None
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE): raise RuntimeError("timeout")
        tv = int(solver.ObjectiveValue())
        wit = ([lab for lab, v in R1['faults'] if solver.Value(x1[v])], [lab for lab, v in R2['faults'] if solver.Value(x2[v])])
        return tv, wit

    def m_phys(self, A, ub=None):
        """min over tau, tau' of min t.  Returns (t, (tau, tau', witness))."""
        runs = []
        for ks in itertools.product(*[self.positions[lt] for lt in A]):
            tau = tuple(zip(A, ks))
            R = self.run_tau(tau)
            if R is None: return 0, (tau, tau, 'final erasure')
            runs.append((tau, R))
        best = (None, None); cur = ub
        for i in range(len(runs)):
            for j in range(i, len(runs)):
                t, wit = self.pair_min_t(runs[i][1], runs[j][1], ub=cur)
                if t is not None and (best[0] is None or t < best[0]):
                    best = (t, (runs[i][0], runs[j][0], wit)); cur = t - 1
                    if t == 0: return best
                    if cur < 0: return best
        return best

    def frontier(self, max_nl, lifetimes=None, verbose=True):
        lts = lifetimes if lifetimes is not None else self.lifetimes
        res = {}
        for nl in range(0, max_nl + 1):
            t0 = time.time(); best = None; cnt = 0
            for A in itertools.combinations(lts, nl):
                cnt += 1
                t, wit = self.m_phys(A, ub=(None if best is None else best[0] - 1))
                if t is not None and (best is None or t < best[0]):
                    best = (t, A, wit)
                    if t == 0: break
            res[nl] = best
            if verbose: print(f"{self.c.name} rounds={self.rounds} PHYSICAL n_l={nl}: m_phys = {best[0] if best else None} over {cnt} lost-sets ({time.time()-t0:.1f}s)  {best[1] if best else ''}", flush=True)
            if best and best[0] == 0: break
        return res

if __name__ == "__main__":
    kind = sys.argv[1]; d = int(sys.argv[2]); rounds = int(sys.argv[3]); mk = int(sys.argv[4])
    basis = sys.argv[5] if len(sys.argv) > 5 else 'Z'
    circ = CCCircuit(d) if kind == 'cc' else surface_code(d)
    Physical(circ, rounds, final_basis=basis).frontier(mk)
