import json, sys
sys.path.insert(0,'.')
from cc_envelope import mitm_frontier
from cc_circuit import CCCircuit
lay = json.load(open('cegar_split_d5_best.json'))
c = CCCircuit(5, layers=lay); c.name = 'split5'
for b in ('Z','X'):
    print("memory", b, flush=True)
    mitm_frontier(c, 2, 2, 5, basis=b)
