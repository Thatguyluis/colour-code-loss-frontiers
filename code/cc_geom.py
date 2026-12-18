"""Triangular 6.6.6 color code geometry, extracted from Stim's generated layout.
Faces: list of sorted data-qubit index lists (relabelled 0..n-1). Coordinates kept."""
import stim, numpy as np, itertools

def color_code(d):
    c = stim.Circuit.generated("color_code:memory_xyz", distance=d, rounds=2)
    coords = c.get_final_qubit_coordinates()
    anc = set(); touch = {}
    for inst in c.flattened():
        if inst.name == "CX":
            t = [q.value for q in inst.targets_copy()]
            for a, b in zip(t[::2], t[1::2]):
                touch.setdefault(b, []).append(a)   # data -> ancilla
        if inst.name == "MR":
            anc |= {q.value for q in inst.targets_copy()}
    data = sorted(q for q in coords if q not in anc)
    idx = {q: i for i, q in enumerate(data)}
    faces = []
    for a in sorted(anc):
        faces.append(sorted(set(idx[q] for q in touch[a])))
    dc = {idx[q]: coords[q] for q in data}
    fc = [coords[a] for a in sorted(anc)]
    return data, faces, dc, fc

def gf2_rank(M):
    M = M.copy() % 2; r = 0; rows, cols = M.shape
    for c in range(cols):
        piv = [i for i in range(r, rows) if M[i, c]]
        if not piv: continue
        M[[r, piv[0]]] = M[[piv[0], r]]
        for i in range(rows):
            if i != r and M[i, c]: M[i] ^= M[r]
        r += 1
        if r == rows: break
    return r

def check_matrix(n, faces):
    H = np.zeros((len(faces), n), dtype=np.uint8)
    for i, f in enumerate(faces): H[i, f] = 1
    return H

def face_colors(faces):
    """3-colour faces so that faces sharing a qubit... (faces sharing an edge get different colours)."""
    m = len(faces); adj = [[j for j in range(m) if j != i and len(set(faces[i]) & set(faces[j])) >= 2] for i in range(m)]
    col = [-1]*m
    def rec(i):
        if i == m: return True
        for c in range(3):
            if all(col[j] != c for j in adj[i]):
                col[i] = c
                if rec(i+1): return True
        col[i] = -1; return False
    assert rec(0); return col

def min_weight_logical(n, H):
    """Exhaustive min weight of a vector in ker H not in rowspace H (CSS, self-dual X=Z)."""
    import itertools
    m, _ = H.shape
    # enumerate all combos of stabilizers (2^m) and check against candidate low-weight? Use ILP instead.
    import highspy
    best = None
    # ILP: minimise sum x_i  s.t. H x = 0 mod 2, and x anticommutes-with-nothing... need "not stabilizer": require <L,x> = 1 for logical L.
    return None

if __name__ == "__main__":
    for d in (3,5,7):
        data, faces, dc, fc = color_code(d)
        n = len(data); H = check_matrix(n, faces)
        r = gf2_rank(H)
        ws = sorted(set(len(f) for f in faces))
        col = face_colors(faces)
        print(f"d={d} n={n} faces={len(faces)} rank={r} k={n-2*r} weights={ws} colours={[col.count(c) for c in range(3)]}")
        # commutation of X and Z checks (same faces): all overlaps even
        ok = all((len(set(a)&set(b))%2==0) for a in faces for b in faces)
        print("  commute:", ok)
