import sys, itertools
sys.path.insert(0, __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..'))
from tojson import vals_to_layers
FACES=[[1,2,3,4],[0,1,3,5],[3,4,5,6]]
def valid(layers):
    lay={}
    for l,L in enumerate(layers):
        for (k,f,q) in L:
            if (k,f,q) in lay: return False
            lay[(k,f,q)]=l
    if len(lay)!=24: return False
    for l,L in enumerate(layers):
        qs=[q for (_,_,q) in L]
        if len(qs)!=len(set(qs)): return False
    for f in range(3):
        for k in 'XZ':
            if len({lay[(k,f,q)] for q in FACES[f]})!=4: return False
        for g in range(3):
            S=set(FACES[f])&set(FACES[g])
            if sum(lay[('X',f,q)]<lay[('Z',g,q)] for q in S)%2: return False
    return True
n=bad=0
for line in open(sys.argv[1]):
    p=line.split()
    if len(p)<24: continue
    n+=1
    if not valid(vals_to_layers([int(x) for x in p[:24]])): bad+=1
print("validity checked",n,"invalid",bad)
