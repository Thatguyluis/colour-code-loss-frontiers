"""CP-SAT enumeration of the sub-case with the X- and Z-check of F0 fixed; writes 24-value lines."""
import sys, time
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..'))
from d3_all import build_model
from ortools.sat.python import cp_model
xv=[int(x) for x in sys.argv[1:5]]; zv=[int(x) for x in sys.argv[5:9]]
m,L=build_model()
for q,v in zip([1,2,3,4],xv): m.Add(L[('X',0,q)]==v)
for q,v in zip([1,2,3,4],zv): m.Add(L[('Z',0,q)]==v)
FACES=[[1,2,3,4],[0,1,3,5],[3,4,5,6]]
order=[('XZ'[a&1], a>>1, FACES[a>>1][k]) for a in range(6) for k in range(4)]
out=open(sys.argv[9],'w')
class CB(cp_model.CpSolverSolutionCallback):
    def __init__(s): super().__init__(); s.k=0
    def on_solution_callback(s):
        s.k+=1; out.write(" ".join(str(s.Value(L[key])) for key in order)+"\n")
solver=cp_model.CpSolver(); solver.parameters.enumerate_all_solutions=True; solver.parameters.num_workers=1
cb=CB(); t0=time.time(); st=solver.Solve(m,cb); out.close()
print("sub2", xv, zv, solver.StatusName(st), "count", cb.k, f"{time.time()-t0:.0f}s")
