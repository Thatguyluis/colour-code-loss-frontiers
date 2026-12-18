"""Convert d3enum 24-value lines to/from d3_all.py JSON layer lists."""
import sys, json
FACES=[[1,2,3,4],[0,1,3,5],[3,4,5,6]]
KEYS=[(k,f,q) for f in range(3) for q in FACES[f] for k in ('X','Z')]   # d3_all L.items() order
def vals_to_layers(v):
    lay={}
    for a in range(6):
        for k in range(4): lay[('XZ'[a&1], a>>1, FACES[a>>1][k])]=v[a*4+k]
    layers=[[] for _ in range(6)]
    for key in KEYS: layers[lay[key]].append(list(key))
    return layers
def layers_to_vals(layers):
    lay={}
    for l,L in enumerate(layers):
        for (k,f,q) in L: lay[(k,f,q)]=l
    return [lay[('XZ'[a&1], a>>1, FACES[a>>1][k])] for a in range(6) for k in range(4)]
def canon(layers):
    return json.dumps([sorted(map(list,L)) for L in layers])
if __name__=="__main__":
    mode=sys.argv[1]
    if mode=="tojson":
        for line in sys.stdin:
            p=line.split()
            if len(p)<24: continue
            print(json.dumps(vals_to_layers([int(x) for x in p[:24]])))
    elif mode=="tovals":
        for line in sys.stdin:
            line=line.strip()
            if line: print(" ".join(map(str,layers_to_vals(json.loads(line)))))
