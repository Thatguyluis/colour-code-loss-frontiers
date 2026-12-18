import json, sys
sys.path.insert(0,'.')
from cc_envelope import mitm_frontier
from cc_circuit import CCCircuit
lay = json.load(open('schedule_d5_n1best.json'))
c = CCCircuit(5, layers=lay); c.name = 'd5n1best'
for b in ('Z','X'):
    print("memory", b, flush=True)
    mitm_frontier(c, 2, 4, 5, basis=b)
