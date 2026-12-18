"""Exact physical (skip-gate) frontier for RoleCircuit: tau-enumeration; per pair (tau, tau') minimise
t = max(|P|, |P'|) (DEPOLARIZE2 groups) over explanations with equal visible records and different logicals.
m_phys(A) = min over pairs; (n_l, n_p) correctable iff n_p < min_{|A|=n_l} m_phys(A)."""
import itertools, sys, time
import numpy as np
from rolecirc import RoleCircuit, colour_code_rc, surface_code_rc, midswap, endswap
from symsim import Form
from cc_envelope import rows_from_forms, project_rows
from ortools.sat.python import cp_model

class PhysRC:
    def __init__(self, rc, rounds, basis='Z'):
        self.rc = rc; self.rounds = rounds; self.basis = basis; self.n = rc.n
        out = rc.execute(rounds, basis, mode='physical', faults=False)
        self.lifetimes = out['lifetimes']
        # gate counts per lifetime: recompute by a dry run counting slots
        self.positions = {lt: list(range(out['lt_gates'].get(lt, 0) + 1)) for lt in self.lifetimes}
        self.cache = {}
    def count_gates(self, lt):
        out = self.rc.execute(self.rounds, self.basis, mode='env')
        cnt = {}
        for lab, v in out['vars']:
            if lab[0] in ('D', 'T'):
                l = lab[1]
                if l == lt and lab[2] != ('prep', 0) and not (isinstance(lab[2], tuple) and lab[2][0] in ('prep', 'meas')):
                    cnt[l] = cnt.get(l, 0) + 1
        # D vars come in X/Z pairs per slot, T vars one per slot
        n_slots = 0
        seen = set()
        for lab, v in out['vars']:
            if lab[0] in ('D', 'T') and lab[1] == lt and isinstance(lab[2], tuple) and lab[2][0] == 'g':
                seen.add(lab[2])
        return len(seen)

    def run_tau(self, tau):
        if tau in self.cache: return self.cache[tau]
        out = self.rc.execute(self.rounds, self.basis, mode='physical', losses=list(tau), faults=True)
        dets = self.rc.detectors(out, self.rounds, self.basis)
        rec = [f for lab, f, l in dets] + [f for f, l in out['final']]
        mask = [f is not None for f in rec]
        sup = self.rc.logical_avoiding(out['lost_final'], self.basis)
        if sup is None: R = None
        else:
            lf = Form(0, 1 << out['lam'])
            for q in sup: lf = lf ^ out['final'][q][0]
            fvars = set(v for g in out['groups'] for v in g)
            R = dict(rec=rec, mask=mask, lf=lf, nv=out['sim'].nvars, groups=out['groups'], faults=[(lab, v) for lab, v in out['vars'] if lab[0] == 'F'], fvars=fvars)
        self.cache[tau] = R
        return R

    def pair_min_t(self, R1, R2, ub=None, time_limit=120):
        if R1['mask'] != R2['mask']: raise RuntimeError("mask mismatch")
        vis = [i for i, m in enumerate(R1['mask']) if m]
        A1 = rows_from_forms([R1['rec'][i] for i in vis] + [R1['lf']], R1['nv'])
        A2 = rows_from_forms([R2['rec'][i] for i in vis] + [R2['lf']], R2['nv'])
        c1 = np.array([R1['rec'][i].c for i in vis] + [R1['lf'].c], dtype=np.uint8)
        c2 = np.array([R2['rec'][i].c for i in vis] + [R2['lf'].c], dtype=np.uint8)
        b = (c1 ^ c2); b[-1] ^= 1
        W1 = sorted(R1['fvars']); W2 = sorted(R2['fvars'])
        F1 = [j for j in range(R1['nv']) if j not in R1['fvars']]; F2 = [j for j in range(R2['nv']) if j not in R2['fvars']]
        MF = np.concatenate([A1[:, F1], A2[:, F2]], axis=1); MW = np.concatenate([A1[:, W1], A2[:, W2]], axis=1)
        proj = project_rows(MF, MW, b)
        if proj is None: return None, None
        PW, pb = proj
        if PW.shape[0] == 0: return 0, ([], [])
        solver = cp_model.CpSolver(); solver.parameters.num_workers = 2; solver.parameters.max_time_in_seconds = time_limit
        kmax = ub if ub is not None else len(R1['groups'])
        for k in range(0, kmax + 1):
            m = cp_model.CpModel()
            x1 = {j: m.NewBoolVar("") for j in W1}; x2 = {j: m.NewBoolVar("") for j in W2}
            xs = [x1[j] for j in W1] + [x2[j] for j in W2]
            bad = False
            for i in range(PW.shape[0]):
                idx = np.nonzero(PW[i])[0]
                if len(idx) == 0:
                    if pb[i]: bad = True; break
                    continue
                sv = m.NewIntVar(0, len(idx)//2 + 1, ""); m.Add(sum(xs[j] for j in idx) == 2*sv + int(pb[i]))
            if bad: return None, None
            def weight(groups, x):
                gi = []
                for g in groups:
                    if len(g) == 1: gi.append(x[g[0]]); continue
                    f = m.NewBoolVar("")
                    for v in g: m.Add(x[v] <= f)
                    gi.append(f)
                return sum(gi)
            m.Add(weight(R1['groups'], x1) <= k); m.Add(weight(R2['groups'], x2) <= k)
            st = solver.Solve(m)
            if st == cp_model.INFEASIBLE: continue
            if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                return k, ([lab for lab, v in R1['faults'] if solver.Value(x1[v])], [lab for lab, v in R2['faults'] if solver.Value(x2[v])])
            raise RuntimeError("timeout")
        return None, None

    def m_phys(self, A, ub=None):
        runs = []
        for ks in itertools.product(*[self.positions[lt] for lt in A]):
            tau = tuple(zip(A, ks))
            R = self.run_tau(tau)
            if R is None: return 0, (tau, tau, 'final erasure')
            runs.append((tau, R))
        best = (None, None); cur = ub
        for i in range(len(runs)):
            for j in range(i, len(runs)):
                if runs[i][1]['mask'] != runs[j][1]['mask']: continue
                t, wit = self.pair_min_t(runs[i][1], runs[j][1], ub=cur)
                if t is not None and (best[0] is None or t < best[0]):
                    best = (t, (runs[i][0], runs[j][0], wit)); cur = t - 1
                    if cur < 0: return best
        return best

    def frontier(self, max_nl, lifetimes=None, ub0=None):
        lts = lifetimes if lifetimes is not None else self.lifetimes
        res = {}
        for nl in range(0, max_nl + 1):
            t0 = time.time(); best = None; cnt = 0; cur = ub0
            for A in itertools.combinations(lts, nl):
                cnt += 1
                t, wit = self.m_phys(A, ub=cur)
                if t is not None and (best is None or t < best[0]):
                    best = (t, A, wit); cur = t - 1
                    if cur < 0: break
            res[nl] = best
            print(f"{self.rc.name} {self.basis}-mem rounds={self.rounds} PHYSICAL n_l={nl}: m_phys = {best[0] if best else None} over {cnt} lost-sets ({time.time()-t0:.1f}s)  {best[1] if best else ''}", flush=True)
            if best and best[0] == 0: break
        return res

if __name__ == "__main__":
    kind = sys.argv[1]; d = int(sys.argv[2]); rounds = int(sys.argv[3]); mk = int(sys.argv[4])
    swapname = sys.argv[5] if len(sys.argv) > 5 else 'none'; basis = sys.argv[6] if len(sys.argv) > 6 else 'Z'
    sw = {'none': None, 'mid': midswap, 'end': endswap}[swapname]
    rc = colour_code_rc(d, swap=sw) if kind == 'cc' else surface_code_rc(d, swap=sw)
    PhysRC(rc, rounds, basis).frontier(mk)
