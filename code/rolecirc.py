"""Atom/role syndrome-extraction circuits (static or with role swaps), symbolic execution, envelope model.

Roles: ('D', q) data role q in 0..n-1; ('A', kind, i) ancilla role of check (kind, i).
Atoms: integers.  A schedule for a round is a list of layers of gates ('X', i, q) / ('Z', j, q) acting on roles,
plus swap events: ('SWAP', kind, i, q) placed inside a layer list as its own pseudo-layer [('SWAP', kind, i, q)]:
the atoms holding roles ('A', kind, i) and ('D', q) exchange roles (Liu et al. Mid-SWAP: atom shuttling, no gate).
schedule(r) may depend on the round parity.

Physical run: trace-out at loss time, skipped gates, masked readout of the lost atom, reload at its next
preparation.  Envelope run: every atom gets, at each of its gate slots, a free Pauli (if the atom is lost and in
data role) or a toggle (if in ancilla role; X toggles for X-ancilla role, Z toggles for Z-ancilla role), plus
faults everywhere (DEPOLARIZE2 groups).

Lifetimes: (atom, lifetime index); a lifetime starts at the atom's preparation and ends at its measurement.
"""
import itertools, json, os
import numpy as np
from symsim import SymSim, Form
from cc_circuit import gf2_solve

class RoleCircuit:
    def __init__(self, n, xchecks, zchecks, schedule, logicalZ, logicalX, name="rc"):
        """schedule: function r -> list of layers (gates on roles, SWAP pseudo-layers)."""
        self.n = n; self.xchecks = [sorted(c) for c in xchecks]; self.zchecks = [sorted(c) for c in zchecks]
        self.nX = len(xchecks); self.nZ = len(zchecks); self.nq = n + self.nX + self.nZ
        self.schedule = schedule; self.logicalZ = list(logicalZ); self.logicalX = list(logicalX); self.name = name
        self.ancs = [('X', i) for i in range(self.nX)] + [('Z', j) for j in range(self.nZ)]
    def init_roles(self):
        roles = {('D', q): q for q in range(self.n)}
        k = self.n
        for kind, i in self.ancs: roles[('A', kind, i)] = k; k += 1
        return roles

    def execute(self, rounds, final_basis='Z', mode='physical', losses=(), faults=True, lost_set=None):
        """mode 'physical': losses = set of (lifetime, k) with lifetime=(atom, idx), k = gate count within lifetime
        at which the atom is lost (after its k-th gate; k=0 before any).  mode 'env': loss-free run registering
        symbolic D/T variables for every lifetime (lost_set unused here; selection happens in the solver).
        Returns dict: rec (list of (label, Form|None)), final (per data role), sim, vars, groups, lam, lifetimes,
        lifetime_of (atom -> current lifetime id at end), role_hist."""
        n = self.n; s = SymSim(self.nq)
        roles = self.init_roles()                 # role -> atom
        atom_role = {a: r for r, a in roles.items()}
        life_idx = {a: 0 for a in range(self.nq)}  # current lifetime index per atom
        gate_cnt = {a: 0 for a in range(self.nq)}  # gates in current lifetime
        lost_now = set(); vars_ = []; groups = []; lifetimes = []; lt_gates = {}
        loss_at = {}
        for (lt, k) in losses: loss_at[lt] = k
        def lt(a): return (a, life_idx[a])
        def maybe_lose(a):
            if mode != 'physical': return
            if loss_at.get(lt(a)) == gate_cnt[a] and a not in lost_now:
                s.LOSS(a); lost_now.add(a)
        def fault_pair(a, b, slot):
            if not faults: return
            g = []
            for q in (a, b):
                if q in lost_now: continue
                vx = s.new_var(); vz = s.new_var()
                vars_.append((('F', q, slot, 'X'), vx)); vars_.append((('F', q, slot, 'Z'), vz))
                s.pauli_form(q, Form(0, 1 << vx), Form(0, 1 << vz)); g += [vx, vz]
            if g: groups.append(g)
        def fault_single(q, slot):
            if not faults or q in lost_now: return
            vx = s.new_var(); vz = s.new_var()
            vars_.append((('F', q, slot, 'X'), vx)); vars_.append((('F', q, slot, 'Z'), vz))
            s.pauli_form(q, Form(0, 1 << vx), Form(0, 1 << vz)); groups.append([vx, vz])
        def flip(q, slot, basis):
            if not faults or q in lost_now: return
            v = s.new_var(); vars_.append((('F', q, slot, basis), v))
            if basis == 'X': s.pauli_form(q, Form(0, 1 << v), Form())
            else: s.pauli_form(q, Form(), Form(0, 1 << v))
            groups.append([v])
        def env_slot(a, slot):
            """Register loss-envelope variable for atom a at its current slot, according to its role."""
            if mode != 'env': return
            role = atom_role[a]
            if role[0] == 'D':
                vx = s.new_var(); vz = s.new_var()
                vars_.append((('D', lt(a), slot, 'X'), vx)); vars_.append((('D', lt(a), slot, 'Z'), vz))
                s.pauli_form(a, Form(0, 1 << vx), Form(0, 1 << vz))
            else:
                basis = 'X' if role[1] == 'X' else 'Z'
                v = s.new_var(); vars_.append((('T', lt(a), gate_cnt[a], basis), v))
                if basis == 'X': s.pauli_form(a, Form(0, 1 << v), Form())
                else: s.pauli_form(a, Form(), Form(0, 1 << v))
        # initial state
        if final_basis == 'X':
            for q in range(n): s.H(q)
        lam = s.new_var()
        if final_basis == 'Z':
            for q in self.logicalX: s.pauli_form(q, Form(0, 1 << lam), Form())
        else:
            for q in self.logicalZ: s.pauli_form(q, Form(), Form(0, 1 << lam))
        for q in range(n):
            lifetimes.append(lt(q)); maybe_lose(q); fault_single(q, ('prep', 0)); env_slot(q, ('prep', 0))
        rec = []
        for r in range(rounds):
            for kind, i in self.ancs:
                a = roles[('A', kind, i)]
                if r > 0 or True:
                    # (re)prepare the atom in the ancilla role at the start of the round
                    if a in lost_now: lost_now.discard(a)
                    if kind == 'X': s.RX(a)
                    else: s.R(a)
                    if r > 0:
                        life_idx[a] += 1
                    gate_cnt[a] = 0
                    lifetimes.append(lt(a))
                    maybe_lose(a)
                    flip(a, ('prep', r), 'Z' if kind == 'X' else 'X')
                    env_slot(a, ('prep', r))
            for li, layer in enumerate(self.schedule(r)):
                for g in layer:
                    if g[0] == 'SWAP':
                        _, kind, i, q = g
                        ra, rd = ('A', kind, i), ('D', q)
                        a1, a2 = roles[ra], roles[rd]
                        roles[ra], roles[rd] = a2, a1
                        atom_role[a1], atom_role[a2] = rd, ra
                        continue
                    if g[0] == 'REV':   # reversed-direction CX between ancilla role and data role (extra gate)
                        _, kind, i, q = g
                        a = roles[('A', kind, i)]; dq = roles[('D', q)]
                        if not (a in lost_now or dq in lost_now):
                            if kind == 'X': s.CX(dq, a)
                            else: s.CX(a, dq)
                        gate_cnt[a] += 1; gate_cnt[dq] += 1; lt_gates[lt(a)] = gate_cnt[a]; lt_gates[lt(dq)] = gate_cnt[dq]
                        maybe_lose(a); maybe_lose(dq)
                        fault_pair(a, dq, ('g', r, li))
                        env_slot(a, ('g', r, li)); env_slot(dq, ('g', r, li))
                        continue
                    kind, i, q = g
                    a = roles[('A', kind, i)]; dq = roles[('D', q)]
                    if not (a in lost_now or dq in lost_now):
                        if kind == 'X': s.CX(a, dq)
                        else: s.CX(dq, a)
                    gate_cnt[a] += 1; gate_cnt[dq] += 1; lt_gates[lt(a)] = gate_cnt[a]; lt_gates[lt(dq)] = gate_cnt[dq]
                    maybe_lose(a); maybe_lose(dq)
                    fault_pair(a, dq, ('g', r, li))
                    env_slot(a, ('g', r, li)); env_slot(dq, ('g', r, li))
            for kind, i in self.ancs:
                a = roles[('A', kind, i)]
                flip(a, ('meas', r), 'Z' if kind == 'X' else 'X')
                env_slot(a, ('meas', r))
                f = s.MX(a) if kind == 'X' else s.M(a)
                rec.append(((kind, i, r), None if a in lost_now else f, lt(a)))
        final = []
        for q in range(n):
            a = roles[('D', q)]
            flip(a, ('meas', rounds), 'X' if final_basis == 'Z' else 'Z')
            env_slot(a, ('meas', rounds))
            fq = s.M(a) if final_basis == 'Z' else s.MX(a)
            final.append((None if a in lost_now else fq, lt(a)))
            rec.append((('D', q), final[-1][0], lt(a)))
        return dict(rec=rec, final=final, sim=s, vars=vars_, groups=groups, lam=lam, lifetimes=sorted(set(lifetimes)), lt_gates=lt_gates,
                    lost_final={q for q in range(n) if roles[('D', q)] in lost_now}, roles=roles, gate_cnt=gate_cnt)

    def detectors(self, out, rounds, final_basis='Z'):
        rec = {lab: f for lab, f, _ in out['rec']}
        reclt = {lab: l for lab, f, l in out['rec']}
        dets = []
        K0 = 'Z' if final_basis == 'Z' else 'X'; K1 = 'X' if final_basis == 'Z' else 'Z'
        n0 = self.nZ if K0 == 'Z' else self.nX; n1 = self.nX if K0 == 'Z' else self.nZ
        chk0 = self.zchecks if K0 == 'Z' else self.xchecks
        for r in range(rounds):
            for i in range(n0):
                z = rec[(K0, i, r)]
                if r == 0: dets.append(((K0, i, 0), z, [reclt[(K0, i, r)]]))
                else:
                    zp = rec[(K0, i, r-1)]
                    dets.append(((K0, i, r), None if (z is None or zp is None) else z ^ zp, [reclt[(K0, i, r)], reclt[(K0, i, r-1)]]))
            if r > 0:
                for i in range(n1):
                    x = rec[(K1, i, r)]; xp = rec[(K1, i, r-1)]
                    dets.append(((K1, i, r), None if (x is None or xp is None) else x ^ xp, [reclt[(K1, i, r)], reclt[(K1, i, r-1)]]))
        for i in range(n0):
            z = rec[(K0, i, rounds-1)]
            fin = [out['final'][q] for q in chk0[i]]
            lts = [reclt[(K0, i, rounds-1)]] + [l for f, l in fin]
            if z is None or any(f is None for f, l in fin): dets.append(((K0 + 'fin', i), None, lts)); continue
            acc = z
            for f, l in fin: acc = acc ^ f
            dets.append(((K0 + 'fin', i), acc, lts))
        return dets

    def logical_avoiding(self, lost_q, basis='Z'):
        checks = self.zchecks if basis == 'Z' else self.xchecks
        L = self.logicalZ if basis == 'Z' else self.logicalX
        if not lost_q: return list(L)
        lost = sorted(lost_q)
        H = np.zeros((len(lost), len(checks)), dtype=np.uint8); b = np.zeros(len(lost), dtype=np.uint8)
        Ls = set(L)
        for r, q in enumerate(lost):
            b[r] = 1 if q in Ls else 0
            for j, c in enumerate(checks):
                if q in c: H[r, j] = 1
        sol = gf2_solve(H, b)
        if sol is None: return None
        v = np.zeros(self.n, dtype=np.uint8)
        for q in L: v[q] ^= 1
        for j in range(len(checks)):
            if sol[j]:
                for q in checks[j]: v[q] ^= 1
        return [q for q in range(self.n) if v[q]]


# ---------- constructors ----------
def static_schedule(layers):
    L = [[tuple(g) for g in lay] for lay in layers]
    return lambda r: L

def colour_code_rc(d, schedule_file=None, swap=None):
    from cc_geom import color_code
    HERE = os.path.dirname(os.path.abspath(__file__))
    data, faces, dc, fc = color_code(d); n = len(data)
    p = schedule_file or os.path.join(HERE, f"schedule_d{d}.json")
    layers = json.load(open(p))
    sched = static_schedule(layers) if swap is None else swap(layers, faces)
    rc = RoleCircuit(n, faces, faces, sched, list(range(n)), list(range(n)), name=f"cc{d}" + ("" if swap is None else "+" + swap.__name__))
    rc.d = d; rc.faces = faces; rc.dc = dc; rc.fc = fc
    return rc

def surface_code_rc(d, swap=None):
    from cc_circuit import surface_code
    c = surface_code(d)
    sched = static_schedule(c.layers) if swap is None else swap(c.layers, None)
    rc = RoleCircuit(c.n, c.xchecks, c.zchecks, sched, c.logicalZ, c.logicalX, name=f"sc{d}" + ("" if swap is None else "+" + swap.__name__))
    rc.d = d; rc.coords = c.coords
    return rc

def midswap(layers, faces=None):
    """Liu et al. Mid-SWAP: after the FIRST CX of each check in round r, swap the ancilla atom with that data atom.
    Rounds alternate the CX order (forward / reversed layers)."""
    fwd = [[tuple(g) for g in lay] for lay in layers]
    rev = [[tuple(g) for g in lay] for lay in layers[::-1]]
    def build(L):
        out = []; seen = set()
        for lay in L:
            out.append(lay)
            sw = []
            for (kind, i, q) in lay:
                if (kind, i) not in seen:
                    seen.add((kind, i)); sw.append(('SWAP', kind, i, q))
            if sw: out.append(sw)
        return out
    F, R = build(fwd), build(rev)
    return lambda r: F if r % 2 == 0 else R

def endswap(layers, faces=None):
    """Swap after the LAST CX of each check (standard SWAP syndrome extraction), alternating order."""
    fwd = [[tuple(g) for g in lay] for lay in layers]
    rev = [[tuple(g) for g in lay] for lay in layers[::-1]]
    def build(L):
        last = {}
        for li, lay in enumerate(L):
            for (kind, i, q) in lay: last[(kind, i)] = (li, q)
        out = []
        for li, lay in enumerate(L):
            rv = [('REV', kind, i, q) for (kind, i), (lj, q) in last.items() if lj == li]
            sw = [('SWAP', kind, i, q) for (kind, i), (lj, q) in last.items() if lj == li]
            if rv: out.append(rv)
            out.append(lay)
            if sw: out.append(sw)
        return out
    F, R = build(fwd), build(rev)
    return lambda r: F if r % 2 == 0 else R


def verify_noiseless(rc, rounds=4, basis='Z'):
    out = rc.execute(rounds, basis, mode='physical', faults=False)
    # remove lam: unknown logical -> detectors should be deterministic and independent of lam; logical = lam
    dets = rc.detectors(out, rounds, basis)
    bad = [(lab, f) for lab, f, _ in dets if f is None or f.m != 0 or f.c]
    L = rc.logicalZ if basis == 'Z' else rc.logicalX
    acc = Form()
    for q in L: acc = acc ^ out['final'][q][0]
    return bad, acc, out['lam']

if __name__ == "__main__":
    for d in (3, 5):
        for sw in (None, midswap, endswap):
            rc = surface_code_rc(d, sw)
            for basis in ('Z', 'X'):
                bad, acc, lam = verify_noiseless(rc, 4, basis)
                print(rc.name, basis, "nondet", len(bad), "logical", acc, "lam=v%d" % lam)
    for d in (3, 5):
        rc = colour_code_rc(d)
        for basis in ('Z', 'X'):
            bad, acc, lam = verify_noiseless(rc, 3, basis)
            print(rc.name, basis, "nondet", len(bad), "logical", acc, "lam=v%d" % lam)
