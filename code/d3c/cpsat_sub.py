"""CP-SAT count of valid schedules with X-ancilla of F0 fixed to given layers (sub-case cross-check)."""
import sys, time
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..'))
from d3_all import build_model
from ortools.sat.python import cp_model
vals=[int(x) for x in sys.argv[1:5]]   # layers of X0 on qubits 1,2,3,4
m,L=build_model()
for q,v in zip([1,2,3,4],vals): m.Add(L[('X',0,q)]==v)
class CB(cp_model.CpSolverSolutionCallback):
    def __init__(s): super().__init__(); s.k=0
    def on_solution_callback(s): s.k+=1
solver=cp_model.CpSolver(); solver.parameters.enumerate_all_solutions=True; solver.parameters.num_workers=1
cb=CB(); t0=time.time(); st=solver.Solve(m,cb)
print("X0 =",vals,"CP-SAT status",solver.StatusName(st),"count",cb.k,f"{time.time()-t0:.0f}s")
