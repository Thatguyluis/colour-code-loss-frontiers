"""Exact minimum-weight solution of  sum_{j in S} c_j = target  (GF(2), columns as Python ints) with |S| <= wmax,
by meet-in-the-middle, with the pair table shared across targets.  Columns are grouped (one fault = one group;
at most one column per group is ever needed).
"""
import itertools

class MITMTable:
    def __init__(self, cols, groups):
        self.cols = cols; self.groups = groups; self.ncol = len(cols)
        self.single = {}
        for j in range(self.ncol): self.single.setdefault(cols[j], []).append(j)
        self._pairs = None
    def pairs(self):
        if self._pairs is None:
            P = {}
            cols, groups = self.cols, self.groups
            for j in range(self.ncol):
                cj = cols[j]; gj = groups[j]
                for k in range(j+1, self.ncol):
                    if groups[k] == gj: continue
                    P.setdefault(cj ^ cols[k], []).append((j, k))
            self._pairs = P
        return self._pairs
    def query(self, target, wmax):
        cols, groups = self.cols, self.groups
        if target == 0: return 0, []
        if target in self.single: return 1, [self.single[target][0]]
        if wmax < 2: return None, None
        P = self.pairs()
        if target in P: return 2, list(P[target][0])
        if wmax < 3: return None, None
        for j in range(self.ncol):
            for (a, b) in P.get(target ^ cols[j], ()):
                if groups[a] != groups[j] and groups[b] != groups[j]: return 3, [j, a, b]
        if wmax < 4: return None, None
        for s, plist in P.items():
            q = P.get(target ^ s)
            if q is None: continue
            for (a, b) in plist:
                for (c, d) in q:
                    if len({groups[a], groups[b], groups[c], groups[d]}) == 4: return 4, [a, b, c, d]
        if wmax < 5: return None, None
        for j in range(self.ncol):
            for k in range(j+1, self.ncol):
                if groups[k] == groups[j]: continue
                sjk = cols[j] ^ cols[k]
                for l in range(k+1, self.ncol):
                    if groups[l] in (groups[j], groups[k]): continue
                    s = sjk ^ cols[l]
                    q = P.get(target ^ s)
                    if q is None: continue
                    for (c, d) in q:
                        if len({groups[j], groups[k], groups[l], groups[c], groups[d]}) == 5: return 5, [j, k, l, c, d]
        if wmax < 6: return None, None
        raise NotImplementedError("weight > 5")

def min_weight(cols, groups, target, wmax):
    return MITMTable(cols, groups).query(target, wmax)
