import sys, os, json, time
from framemodel import FrameModel
from cc_circuit import CCCircuit, surface_code, dual
from lean_export import emit_cert
kind, d, rounds, max_nl, name = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
circ = {'cc': CCCircuit, 'sc': surface_code, 'ccX': lambda d: dual(CCCircuit(d)), 'scX': lambda d: dual(surface_code(d))}[kind](d)
fr = FrameModel(circ, rounds).frontier(max_nl)
fr = {nl: v for nl, v in fr.items() if v is not None}
json.dump({nl: [v[0], list(map(list, v[1]))] for nl, v in fr.items()}, open(f"frontier_{name}.json", "w"))
out = os.environ.get("LEAN_OUT", os.path.join("..", "lean", "Loss"))
os.makedirs(out, exist_ok=True)
open(os.path.join(out, name + ".lean"), "w").write(emit_cert(kind, d, rounds, max_nl, name, fr))
print("wrote", name)
