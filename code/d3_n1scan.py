"""For each d=3 schedule with d_circ = 3 (d3_dcirc3_schedules.jsonl), compute D_env(1) in both memories exactly;
report the best (max of min over memories) and whether 3,2 / 3,2 occurs."""
import json, sys, time
from cc_circuit import CCCircuit, dual
from cc_envelope import EnvFrontier, D_env_mitm
def d1(lay):
    c = CCCircuit(3, layers=lay); out = {}
    for basis in ('Z','X'):
        ef = EnvFrontier(c, 2, basis)
        best = 9
        for lt in ef.lifetimes if hasattr(ef,'lifetimes') else []:
            pass
        out[basis] = ef
    return out
if __name__ == "__main__":
    from cc_envelope import mitm_frontier
    import io, contextlib
    lines = [json.loads(l) for l in open(sys.argv[1])]
    start = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    best = None; t0 = time.time(); hist = {}
    for i, lay in enumerate(lines[start:], start):
        lay = [[tuple(x) for x in L] for L in lay]
        c = CCCircuit(3, layers=lay)
        vals = []
        for basis in ('Z', 'X'):
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                res = mitm_frontier(c, 2, 1, 3, basis=basis)
            txt = buf.getvalue()
            # parse "n_l=1: D_env = k"
            k = None
            for line in txt.splitlines():
                if 'n_l=1' in line and 'D_env' in line:
                    k = int(line.split('D_env =')[1].split()[0])
            vals.append(k)
        key = tuple(vals); hist[key] = hist.get(key, 0) + 1
        if best is None or min(vals) > min(best[0]) or (min(vals) == min(best[0]) and sum(vals) > sum(best[0])):
            best = (vals, i, lay); print("best so far", vals, "index", i, json.dumps(lay), flush=True)
            if vals == [2, 2]: json.dump(lay, open("schedule_d3_dcirc3_n1best.json", "w"))
        if (i + 1) % 100 == 0: print(i + 1, "done", hist, f"{time.time()-t0:.0f}s", flush=True)
    print("FINAL", hist, best[:2])
