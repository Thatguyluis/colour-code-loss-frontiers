"""Symbolic stabilizer simulator over GF(2).

A CHP-style tableau in which every phase is an affine form over symbolic bits:
  form = (const, mask)  with mask a Python int whose bit v stands for free variable v.
Non-deterministic measurements create a fresh free variable; deterministic ones return an
affine form in earlier variables.  This gives the exact joint distribution of all outcomes
of a Clifford circuit with resets, as an affine subspace (all free variables uniform).

Supported: H, S, CX, CZ, X, Y, Z, reset-to-|0> (R), measure Z (M), measure X (MX),
reset-to-|+> (RX), 'trace out' = reset to a random computational state (LOSS: equivalent
to measuring and forgetting; for the remaining qubits this is the partial trace).
Qubit count fixed at construction.
"""
import numpy as np

class Form:
    __slots__ = ("c", "m")
    def __init__(self, c=0, m=0):
        self.c = c & 1; self.m = m
    def __xor__(self, o):
        return Form(self.c ^ o.c, self.m ^ o.m)
    def __repr__(self):
        vs = [i for i in range(self.m.bit_length()) if (self.m >> i) & 1]
        return ("1^" if self.c else "") + "^".join(f"v{i}" for i in vs) if (vs or self.c) else "0"
    def is_const(self): return self.m == 0

class SymSim:
    def __init__(self, n):
        self.n = n
        # tableau rows: 2n stabilizer/destabilizer generators; row r: x[r] (n bits), z[r] (n bits), phase form
        self.x = np.zeros((2*n, n), dtype=np.uint8)
        self.z = np.zeros((2*n, n), dtype=np.uint8)
        for i in range(n):
            self.x[i, i] = 1          # destabilizers X_i
            self.z[n+i, i] = 1        # stabilizers Z_i
        self.ph = [Form() for _ in range(2*n)]   # phase: 1 means generator is -P
        self.nvars = 0
        self.rand_log = []           # list of (label, var) for random outcomes

    def new_var(self):
        v = self.nvars; self.nvars += 1; return v

    # --- Clifford gates (Aaronson-Gottesman update rules) ---
    def H(self, q):
        for r in range(2*self.n):
            if self.x[r, q] and self.z[r, q]:
                self.ph[r] = self.ph[r] ^ Form(1)
            self.x[r, q], self.z[r, q] = self.z[r, q], self.x[r, q]
    def S(self, q):
        for r in range(2*self.n):
            if self.x[r, q] and self.z[r, q]:
                self.ph[r] = self.ph[r] ^ Form(1)
            self.z[r, q] ^= self.x[r, q]
    def CX(self, c, t):
        for r in range(2*self.n):
            if self.x[r, c] and self.z[r, t] and (self.x[r, t] ^ self.z[r, c] ^ 1):
                self.ph[r] = self.ph[r] ^ Form(1)
            self.x[r, t] ^= self.x[r, c]
            self.z[r, c] ^= self.z[r, t]
    def CZ(self, a, b):
        self.H(b); self.CX(a, b); self.H(b)
    def X(self, q):
        for r in range(2*self.n):
            if self.z[r, q]: self.ph[r] = self.ph[r] ^ Form(1)
    def Z(self, q):
        for r in range(2*self.n):
            if self.x[r, q]: self.ph[r] = self.ph[r] ^ Form(1)
    def Y(self, q):
        self.X(q); self.Z(q)
    def pauli_form(self, q, xf: 'Form', zf: 'Form'):
        """Apply X_q^{xf} Z_q^{zf} with symbolic exponents (affine forms)."""
        for r in range(2*self.n):
            if self.z[r, q] and (xf.c or xf.m): self.ph[r] = self.ph[r] ^ xf
            if self.x[r, q] and (zf.c or zf.m): self.ph[r] = self.ph[r] ^ zf

    # --- row operations ---
    def _g(self, x1, z1, x2, z2):
        if x1 == 0 and z1 == 0: return 0
        if x1 == 1 and z1 == 1: return z2 - x2
        if x1 == 1 and z1 == 0: return z2 * (2*x2 - 1)
        return x2 * (1 - 2*z2)
    def rowsum(self, h, i):
        """row h <- row h * row i  (phases: 2r_h + 2r_i + sum g mod 4 -> r_h)."""
        s = 0
        for q in range(self.n):
            s += self._g(int(self.x[i, q]), int(self.z[i, q]), int(self.x[h, q]), int(self.z[h, q]))
        # s is even (rows commute); new phase bit = r_h ^ r_i ^ (s/2 mod 2)
        extra = (s // 2) & 1   # s may be negative; python // floors; s is even so fine
        extra = ((s % 4) // 2) & 1
        self.ph[h] = self.ph[h] ^ self.ph[i] ^ Form(extra)
        self.x[h] ^= self.x[i]; self.z[h] ^= self.z[i]

    # --- measurement in Z basis; returns Form ---
    def M(self, q, label=None):
        n = self.n
        p = [r for r in range(n, 2*n) if self.x[r, q]]
        if p:
            p = p[0]
            # random outcome
            for r in range(2*n):
                if r != p and self.x[r, q]:
                    self.rowsum(r, p)
            self.x[p-n] = self.x[p].copy(); self.z[p-n] = self.z[p].copy(); self.ph[p-n] = self.ph[p]
            self.x[p] = 0; self.z[p] = 0; self.z[p, q] = 1
            v = self.new_var()
            self.ph[p] = Form(0, 1 << v)
            self.rand_log.append((label, v))
            return Form(0, 1 << v)
        # deterministic: accumulate
        sx = np.zeros(n, dtype=np.uint8); sz = np.zeros(n, dtype=np.uint8); sph = Form(); s_acc = 0
        # emulate scratch row
        xs = np.zeros(n, dtype=np.uint8); zs = np.zeros(n, dtype=np.uint8); phs = Form()
        for i in range(n):
            if self.x[i, q]:
                # rowsum(scratch, i+n)
                j = i + n
                s = 0
                for qq in range(n):
                    s += self._g(int(self.x[j, qq]), int(self.z[j, qq]), int(xs[qq]), int(zs[qq]))
                extra = ((s % 4) // 2) & 1
                phs = phs ^ self.ph[j] ^ Form(extra)
                xs ^= self.x[j]; zs ^= self.z[j]
        return phs
    def MX(self, q, label=None):
        self.H(q); f = self.M(q, label); self.H(q); return f
    def R(self, q):
        f = self.M(q)
        if not f.is_const() or f.c:
            # conditionally flip: apply X^f
            self.pauli_form(q, f, Form())
    def RX(self, q):
        self.H(q); self.R(q); self.H(q)
    def LOSS(self, q):
        """Trace out q: measure and forget (reduced state of the rest is exact); q itself is left in |0>/|1>
        with a free variable; its later gates must be removed by the caller."""
        self.M(q, label=("loss", q))

    def expect(self, xs, zs):
        """Return the affine form of the outcome of measuring the Pauli X^{xs} Z^{zs} (0/1 arrays), if
        deterministic in the current state, else None (does not change the state)."""
        n = self.n
        # check commutation with all stabilizers
        for r in range(n, 2*n):
            if (int(self.x[r] @ zs) + int(self.z[r] @ xs)) % 2: return None
        # express as product of stabilizers: find combination via destabilizer anticommutation
        xs_ = np.zeros(n, dtype=np.uint8); zs_ = np.zeros(n, dtype=np.uint8); phs = Form()
        for i in range(n):
            # destabilizer i anticommutes with P iff stabilizer i is in the product
            if (int(self.x[i] @ zs) + int(self.z[i] @ xs)) % 2:
                j = i + n
                s = 0
                for qq in range(n):
                    s += self._g(int(self.x[j, qq]), int(self.z[j, qq]), int(xs_[qq]), int(zs_[qq]))
                extra = ((s % 4) // 2) & 1
                phs = phs ^ self.ph[j] ^ Form(extra)
                xs_ ^= self.x[j]; zs_ ^= self.z[j]
        assert (xs_ == xs).all() and (zs_ == zs).all()
        return phs


if __name__ == "__main__":
    # self-tests
    s = SymSim(2); s.H(0); s.CX(0, 1)
    a = s.M(0); b = s.M(1); print("bell:", a, b)          # same variable
    s = SymSim(1); s.H(0); print("plus Z:", s.M(0));
    s = SymSim(1); s.X(0); print("X|0> M:", s.M(0))
    s = SymSim(3); s.H(0); s.CX(0,1); s.CX(1,2); s.Z(1)
    print("GHZ with Z1, MX all:", s.MX(0), s.MX(1), s.MX(2))
    # Steane code: prepare logical |0> via measuring stabilizers, then test determinism
    faces = [[0,1,2,3],[1,2,4,5],[2,3,5,6]]
    s = SymSim(7)
    outs = [s.expect(np.array([1 if i in f else 0 for i in range(7)],dtype=np.uint8), np.zeros(7,dtype=np.uint8)) for f in faces]
    print("X faces on |0000000>:", outs)
