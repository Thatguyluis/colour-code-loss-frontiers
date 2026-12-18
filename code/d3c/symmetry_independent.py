"""Independent check of the paper's symmetry claim, written for this audit only.

The paper says: the set of 178,560 schedules with D_env(0)=3 in both memories is closed
under the layout's symmetry group of order 12 (the six qubit permutations that permute the
three faces, times the X-Z duality), and splits into 14,880 orbits, all of full size 12.
"""
import json, sys, itertools
FACES = {0: [1, 2, 3, 4], 1: [0, 1, 3, 5], 2: [3, 4, 5, 6]}

# qubit permutations that map the face set to itself
def face_perms():
    out = []
    for p in itertools.permutations(range(7)):
        fs = {frozenset(p[q] for q in FACES[f]) for f in FACES}
        if fs == {frozenset(FACES[f]) for f in FACES}:
            out.append(p)
    return out

def apply(sched, p, dual):
    """sched: dict (kind, face, qubit) -> layer. Returns the transformed dict."""
    newfaces = {}
    for f in FACES:
        img = frozenset(p[q] for q in FACES[f])
        for g in FACES:
            if frozenset(FACES[g]) == img:
                newfaces[f] = g
    out = {}
    for (k, f, q), l in sched.items():
        kk = ('Z' if k == 'X' else 'X') if dual else k
        out[(kk, newfaces[f], p[q])] = l
    return out

def to_key(sched):
    return tuple(sorted((k, f, q, l) for (k, f, q), l in sched.items()))

def load(path):
    out = []
    for line in open(path):
        layers = json.loads(line)
        s = {}
        for l, L in enumerate(layers):
            for (k, f, q) in L:
                s[(k, f, q)] = l
        out.append(s)
    return out

if __name__ == "__main__":
    perms = face_perms()
    print("qubit permutations preserving the face set:", len(perms))
    group = [(p, d) for p in perms for d in (False, True)]
    print("group order with the X-Z duality:", len(group))
    scheds = load(sys.argv[1])
    print("schedules read:", len(scheds))
    keys = {to_key(s) for s in scheds}
    assert len(keys) == len(scheds), "duplicate schedules in the file"
    # closure
    notclosed = 0
    for s in scheds:
        for (p, d) in group:
            if to_key(apply(s, p, d)) not in keys:
                notclosed += 1
                break
    print("schedules whose orbit leaves the set:", notclosed)
    # orbits
    seen = set(); orbits = []; sizes = {}
    for s in scheds:
        k = to_key(s)
        if k in seen: continue
        orb = {to_key(apply(s, p, d)) for (p, d) in group}
        seen |= orb
        orbits.append(orb); sizes[len(orb)] = sizes.get(len(orb), 0) + 1
    print("orbits:", len(orbits), "orbit sizes:", sizes)
