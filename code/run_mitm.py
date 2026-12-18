import sys
from cc_circuit import CCCircuit, surface_code
from cc_envelope import mitm_frontier
kind=sys.argv[1]; d=int(sys.argv[2]); rounds=int(sys.argv[3]); mk=int(sys.argv[4]); wmax=int(sys.argv[5]) if len(sys.argv)>5 else 5
circ = CCCircuit(d) if kind=='cc' else surface_code(d)
basis=sys.argv[6] if len(sys.argv)>6 else 'Z'
mitm_frontier(circ, rounds, mk, wmax, basis=basis)
