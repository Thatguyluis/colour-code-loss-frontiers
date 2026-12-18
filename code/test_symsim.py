import numpy as np, stim, random, itertools
from symsim import SymSim, Form
random.seed(1)
def rand_circuit(n, L):
    ops=[]
    for _ in range(L):
        r=random.random()
        if r<0.25: ops.append(("H",random.randrange(n)))
        elif r<0.4: ops.append(("S",random.randrange(n)))
        elif r<0.7:
            a,b=random.sample(range(n),2); ops.append(("CX",a,b))
        elif r<0.85: ops.append(("M",random.randrange(n)))
        elif r<0.93: ops.append(("R",random.randrange(n)))
        else: ops.append(("MX",random.randrange(n)))
    return ops
def run_sym(n,ops):
    s=SymSim(n); forms=[]
    for op in ops:
        if op[0]=="H": s.H(op[1])
        elif op[0]=="S": s.S(op[1])
        elif op[0]=="CX": s.CX(op[1],op[2])
        elif op[0]=="M": forms.append(s.M(op[1]))
        elif op[0]=="MX": forms.append(s.MX(op[1]))
        elif op[0]=="R": s.R(op[1])
    return forms, s.nvars
def to_stim(ops):
    c=stim.Circuit()
    for op in ops:
        if op[0] in ("H","S","M","R","MX"): c.append(op[0],[op[1]])
        else: c.append("CX",[op[1],op[2]])
    return c
bad=0
for trial in range(300):
    n=random.randint(2,5); ops=rand_circuit(n,random.randint(5,25))
    forms,nv=run_sym(n,ops)
    if not forms: continue
    c=to_stim(ops); samp=c.compile_sampler().sample(4000)
    observed={tuple(int(b) for b in row) for row in samp}
    # affine space from forms
    space=set()
    for bits in itertools.product([0,1],repeat=nv):
        vec=tuple((f.c ^ (bin(f.m & sum(b<<i for i,b in enumerate(bits))).count('1')&1)) for f in forms)
        space.add(vec)
    if observed!=space:
        # allow unobserved (sampling) only if space larger and observed subset
        if not observed<=space or len(space)>2*len(observed):
            bad+=1; print("MISMATCH",n,ops,len(observed),len(space))
print("bad",bad)
