"""Exact count of valid depth-6 two-ancilla schedules of the d=3 colour code (faces
F0={1,2,3,4}, F1={0,1,3,5}, F2={3,4,5,6}; qubit 3 shared by all), by a tensor
contraction over the shared-qubit layers.  Constraints: each check uses each
qubit of its face once at a layer in 0..5; no qubit is used twice in one layer
(across both checks of its faces); for every X-check/Z-check pair sharing
qubits the number of shared qubits with X before Z is even.  Independent of
CP-SAT; used to cross-check the enumeration total of d3_all.py.
"""
import itertools, collections
import numpy as np

faces = {0: [1, 2, 3, 4], 1: [0, 1, 3, 5], 2: [3, 4, 5, 6]}
# interface qubits: F0-F1 share {1,3}, F0-F2 share {3,4}, F1-F2 share {3,5}
other = {0: [1, 2, 4], 1: [0, 1, 5], 2: [4, 5, 6]}
iface = {0: (1, 4), 1: (1, 5), 2: (4, 5)}   # (first interface qubit, second)
pairs = [(a, b) for a in range(6) for b in range(6) if a != b]  # (x,z) layers on one qubit
pidx = {p: i for i, p in enumerate(pairs)}

def face_counts(f, x3, z3):
    """n[(x_a,z_a),(x_b,z_b)] over configs of face f with its qubit-3 layers fixed."""
    n = np.zeros((30, 30), dtype=np.int64)
    rest = [l for l in range(6) if l != x3]
    restz = [l for l in range(6) if l != z3]
    qa, qb = iface[f]
    oq = other[f]
    for xs in itertools.permutations(rest, 3):
        X = dict(zip(oq, xs)); X[3] = x3
        for zs in itertools.permutations(restz, 3):
            Z = dict(zip(oq, zs)); Z[3] = z3
            if any(X[q] == Z[q] for q in oq):
                continue
            # own-face parity: X_f vs Z_f over all 4 qubits
            if sum(X[q] < Z[q] for q in faces[f]) % 2:
                continue
            n[pidx[(X[qa], Z[qa])], pidx[(X[qb], Z[qb])]] += 1
    return n

def cross(x3f, z3f, x3g, z3g):
    """M[a,b]: a=(x,z) of face f on the shared non-centre qubit, b = same for g.
    Conditions: the four layers on that qubit distinct; X_f vs Z_g parity over
    the two shared qubits even; X_g vs Z_f parity even."""
    M = np.zeros((30, 30), dtype=np.int64)
    for i, (xf, zf) in enumerate(pairs):
        for j, (xg, zg) in enumerate(pairs):
            if len({xf, zf, xg, zg}) < 4:
                continue
            if ((xf < zg) + (x3f < z3g)) % 2:
                continue
            if ((xg < zf) + (x3g < z3f)) % 2:
                continue
            M[i, j] = 1
    return M

total = 0
for perm in itertools.permutations(range(6)):
    x30, z30, x31, z31, x32, z32 = perm
    n0 = face_counts(0, x30, z30)   # [q1, q4]
    n1 = face_counts(1, x31, z31)   # [q1, q5]
    n2 = face_counts(2, x32, z32)   # [q4, q5]
    M01 = cross(x30, z30, x31, z31)  # q1: F0 (rows) vs F1 (cols)
    M02 = cross(x30, z30, x32, z32)  # q4: F0 vs F2
    M12 = cross(x31, z31, x32, z32)  # q5: F1 vs F2
    # sum_{a,b,c,d,e,f} n0[a,c] M01[a,b] n1[b,e] M02[c,d] n2[d,f] M12[e,f]
    T = np.einsum('ac,ab,cd->bd', n0, M01, M02)        # [b,d]
    U = np.einsum('bd,df->bf', T, n2)                  # [b,f]
    W = np.einsum('bf,ef->be', U, M12)                 # [b,e]
    total += int(np.einsum('be,be->', W, n1))
print("total valid depth-6 two-ancilla schedules at d=3:", total)
