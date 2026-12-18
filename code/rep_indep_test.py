"""Regression test: D_env does not depend on which valid logical representative is used.

For each lost set A of size <= NL, the exact MITM solver is run once for every logical
representative that avoids the lost data atoms (the chosen one XOR each subset of the
same-type checks). All runs must give the same D_env.  Usage:
    python3 rep_indep_test.py [schedule.json] [d] [max_nl] [wmax]
"""
import itertools, os, sys, time
from cc_circuit import CCCircuit
from cc_envelope import EnvFrontier, D_env_mitm

sched = sys.argv[1] if len(sys.argv) > 1 else os.environ.get('CC_SCHED3', 'schedule_d3_C.json')
d = int(sys.argv[2]) if len(sys.argv) > 2 else 3
NL = int(sys.argv[3]) if len(sys.argv) > 3 else 2
WMAX = int(sys.argv[4]) if len(sys.argv) > 4 else 3
os.environ['CC_SCHED%d' % d] = sched

bad = tot = 0
t0 = time.time()
for basis in ('Z', 'X'):
    c = CCCircuit(d)
    ef = EnvFrontier(c, 2, basis)
    chk = c.zchecks if basis == 'Z' else c.xchecks
    orig = ef.masked
    for nl in range(NL + 1):
        for A in itertools.combinations(ef.lifetimes, nl):
            A = list(A)
            det_ok, fin_ok, sup0 = orig(A)
            if sup0 is None:
                continue
            lost = {a for (a, r) in A if a < ef.n}
            reps = []
            for k in range(len(chk) + 1):
                for S in itertools.combinations(range(len(chk)), k):
                    rep = set(sup0)
                    for j in S:
                        rep ^= set(chk[j])
                    if not (rep & lost):
                        reps.append(sorted(rep))
            vals = []
            for rep in reps:
                ef.masked = (lambda do, fo, r: (lambda AA: (do, fo, r)))(det_ok, fin_ok, rep)
                w, _ = D_env_mitm(ef, A, wmax=WMAX)
                vals.append(w)
            ef.masked = orig
            tot += 1
            if len(set(vals)) != 1:
                bad += 1
                print("MISMATCH", basis, A, dict(zip(map(tuple, reps), vals)), flush=True)
    print(f"{basis}: lost sets checked so far {tot}, representatives per set up to {2**len(chk)}, "
          f"mismatches {bad} ({time.time()-t0:.0f}s)", flush=True)
print(f"rep_indep_test: {sched} d={d} nl<={NL}: lost sets {tot}, mismatches {bad} ({time.time()-t0:.0f}s)")


def frame_mode(sched, d, NL, WMAX):
    """Same test against the Pauli-frame replica (framemodel.py), the code path where the
    reduction bug lived.  Z-memory of the given schedule."""
    from framemodel import FrameModel
    os.environ['CC_SCHED%d' % d] = sched
    c = CCCircuit(d)
    fm = FrameModel(c, 2)
    chk = c.zchecks
    orig = c.logical_avoiding
    bad = tot = 0
    t0 = time.time()
    for nl in range(NL + 1):
        for A in itertools.combinations(fm.lifetimes, nl):
            A = list(A)
            lost = {a for (a, r) in A if a < fm.n}
            sup0 = orig(lost, 'Z')
            if sup0 is None:
                continue
            reps = []
            for k in range(len(chk) + 1):
                for S in itertools.combinations(range(len(chk)), k):
                    rep = set(sup0)
                    for j in S:
                        rep ^= set(chk[j])
                    if not (rep & lost):
                        reps.append(sorted(rep))
            vals = []
            for rep in reps:
                c.logical_avoiding = (lambda r: (lambda ld, b: r))(rep)
                w, _ = fm.D_env(A, wmax=WMAX)
                vals.append(w)
            c.logical_avoiding = orig
            tot += 1
            if len(set(vals)) != 1:
                bad += 1
                print("FRAME MISMATCH", A, dict(zip(map(tuple, reps), vals)), flush=True)
    print(f"rep_indep_test FRAME: {sched} d={d} nl<={NL}: lost sets {tot}, mismatches {bad} ({time.time()-t0:.0f}s)")
    return bad


if os.environ.get('FRAME'):
    frame_mode(sched, d, NL, WMAX)
