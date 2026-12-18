"""Envelope frontier for RoleCircuit (static or role-swap circuits), exact MITM over fault columns.

Lost lifetime model (memory basis B, fault type TY = X for Z-memory, Z for X-memory):
  * D-slots of the lifetime (atom in data role): free TY Paulis;
  * T-slots (atom in ancilla role of type TY): toggles with even total (relaxation of 'exactly 0 or 2');
  * readouts of the lifetime masked.
Faults: DEPOLARIZE2 groups (only their TY components matter by CSS decoupling).
"""
import itertools, sys, time
import numpy as np
from rolecirc import RoleCircuit, colour_code_rc, surface_code_rc, midswap, endswap
from cc_envelope import rows_from_forms, project_rows
from mitm import MITMTable

class EnvRC:
    def __init__(self, rc, rounds, basis='Z'):
        self.rc = rc; self.rounds = rounds; self.basis = basis; self.n = rc.n
        out = rc.execute(rounds, basis, mode='env'); self.out = out
        self.dets = rc.detectors(out, rounds, basis)
        self.nv = out['sim'].nvars; self.vars = out['vars']; self.groups = out['groups']; self.lam = out['lam']
        self.lifetimes = out['lifetimes']
        self.TY = 'X' if basis == 'Z' else 'Z'
        self.A_det = rows_from_forms([f for lab, f, l in self.dets], self.nv)
        self.A_fin = rows_from_forms([f for f, l in out['final']], self.nv)
        self.fin_lt = [l for f, l in out['final']]
        self.labs = {v: lab for lab, v in self.vars}
        self.gid = {}
        for g_i, g in enumerate(self.groups):
            for v in g: self.gid[v] = g_i
        # per lifetime: D vars (TY) and T vars (TY)
        self.D_of = {}; self.T_of = {}
        for lab, v in self.vars:
            if lab[0] == 'D' and lab[3] == self.TY: self.D_of.setdefault(lab[1], []).append(v)
            if lab[0] == 'T' and lab[3] == self.TY: self.T_of.setdefault(lab[1], []).append(v)
        # base column data: fault columns of type TY
        self.W = [v for lab, v in self.vars if lab[0] == 'F' and lab[-1] == self.TY]
        self.Wgroup = [self.gid[v] for v in self.W]
        self.base_free = [j for j in range(self.nv) if j not in self.labs] + [self.lam]

    def D_env(self, A, wmax=5, exact_segments=True):
        A = set(A)
        lost_q = {q for q in range(self.n) if self.fin_lt[q] in A}
        sup = self.rc.logical_avoiding(lost_q, self.basis)
        if sup is None: return 0, 'final-erasure'
        rows = [self.A_det[i] for i, (lab, f, lts) in enumerate(self.dets) if f is not None and not (set(lts) & A)]
        rows += [self.A_fin[q] for q in range(self.n) if self.fin_lt[q] not in A]
        lrow = np.zeros(self.nv, dtype=np.uint8); lrow[self.lam] = 1
        for q in sup: lrow ^= self.A_fin[q]
        free = list(self.base_free)
        extra_rows = []; extra_b = []
        tog_lists = []
        for lt in A:
            free += self.D_of.get(lt, [])
            tv = self.T_of.get(lt, [])
            if tv:
                if exact_segments: tog_lists.append(tv)
                else:
                    free += tv
                    prow = np.zeros(self.nv, dtype=np.uint8); prow[tv] = 1
                    extra_rows.append(prow); extra_b.append(0)
        M = np.array(rows + extra_rows + [lrow], dtype=np.uint8)
        b = np.array([0]*len(rows) + extra_b + [1], dtype=np.uint8)
        Wcols = list(self.W); Wg = list(self.Wgroup)
        tog_cols_idx = []
        if exact_segments:
            for tv in tog_lists:
                for v in tv: Wcols.append(v); Wg.append(('T', v)); tog_cols_idx.append(v)
        proj = project_rows(M[:, free], M[:, Wcols], b)
        if proj is None: return None, None
        PW, pb = proj
        def pack(col):
            v = 0
            for i in np.nonzero(col)[0]: v |= 1 << int(i)
            return v
        target0 = pack(pb)
        cols, groups, info = [], [], []
        tcol = {}
        for jj, v in enumerate(Wcols):
            c = pack(PW[:, jj])
            if exact_segments and self.labs[v][0] == 'T': tcol[v] = c
            else: cols.append(c); groups.append(Wg[jj]); info.append(self.labs[v])
        bygroup = {}
        for ci, g in enumerate(groups): bygroup.setdefault(g, []).append(ci)
        for g, cis in list(bygroup.items()):
            if len(cis) == 2:
                cols.append(cols[cis[0]] ^ cols[cis[1]]); groups.append(g); info.append((self.TY*2,) + info[cis[0]][1:3])
        seg_opts = []
        for tv in tog_lists:
            opts = [0] + [tcol[a] ^ tcol[bb] for a, bb in itertools.combinations(tv, 2)]
            seg_opts.append(opts)
        best = (None, None)
        table = MITMTable(cols, groups)
        for combo in itertools.product(*seg_opts):
            t = target0
            for h in combo: t ^= h
            w, S = table.query(t, wmax if best[0] is None else best[0] - 1)
            if w is not None and (best[0] is None or w < best[0]):
                best = (w, [info[i] for i in S])
                if w == 0: break
        return best

    def frontier(self, max_nl, wmax=5, verbose=True, stop_at_zero=True, lifetimes=None):
        lts = lifetimes if lifetimes is not None else self.lifetimes
        res = {}
        for nl in range(0, max_nl + 1):
            t0 = time.time(); best = None; cnt = 0; cur = wmax
            for A in itertools.combinations(lts, nl):
                cnt += 1
                w, wit = self.D_env(A, wmax=cur)
                if w is not None and (best is None or w < best[0]):
                    best = (w, A, wit); cur = w - 1
                    if w == 0: break
                if cur < 0: break
            res[nl] = best
            if verbose: print(f"{self.rc.name} {self.basis}-mem rounds={self.rounds} n_l={nl}: D_env = {best[0] if best else f'>{wmax}'} over {cnt} lost-sets ({time.time()-t0:.1f}s)  {best[1] if best else ''}", flush=True)
            if best and best[0] == 0 and stop_at_zero: break
        return res

if __name__ == "__main__":
    kind = sys.argv[1]; d = int(sys.argv[2]); rounds = int(sys.argv[3]); mk = int(sys.argv[4])
    swapname = sys.argv[5] if len(sys.argv) > 5 else 'none'; basis = sys.argv[6] if len(sys.argv) > 6 else 'Z'
    wmax = int(sys.argv[7]) if len(sys.argv) > 7 else 5
    sw = {'none': None, 'mid': midswap, 'end': endswap}[swapname]
    rc = colour_code_rc(d, swap=sw) if kind == 'cc' else surface_code_rc(d, swap=sw)
    ef = EnvRC(rc, rounds, basis)
    print(rc.name, "vars", ef.nv, "lifetimes", len(ef.lifetimes), flush=True)
    ef.frontier(mk, wmax=wmax)
