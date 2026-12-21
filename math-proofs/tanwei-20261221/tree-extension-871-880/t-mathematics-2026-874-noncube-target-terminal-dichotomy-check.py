"""Author cold replay #874. A397, A395, A388 and A387 adjacent."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import random,runpy
P=Path(__file__)
A=runpy.run_path(str(P.with_name("t-tool-2026-dual-circuit-terminal-obstruction.py")))
B=runpy.run_path(str(P.with_name("t-tool-2026-expansion-terminal-obstruction.py")))
build,place,mul,add,sub,dot,norm=(A[k] for k in ("build","place","mul","add","sub","dot","norm"))

def lift(m,r,seed):
    R=random.Random(seed)
    V=list(product(range(2*m),range(r)));E=[]
    for i,j in product(range(m),repeat=2):
        p=list(range(r));R.shuffle(p)
        E.extend(((i,k),(m+j,p[k]),(i+j)%m) for k in range(r))
    return V,E

def exact_work(d):
    m=d["m"];X=d["X"]|d["base_targets"];Y0=d["X"]
    Y={v:mul(d["s"],p) for v,p in Y0.items()}|d["targets"]
    F={}
    for v,w in d["spine"]:
        j=next(i for i,(s0,u) in d["ports"][v].items() if u==w)
        F[v,w]=mul(Q(d["sign"][v],m),d["G"][j])
    for v,L in d["leaf"].items():
        for j,w in L.items():
            F[v,w]=mul(Q(d["sign"][v],m),d["G"][j])
    z={v:(0,)*(m-1) for v in Y0};val=Q(0)
    for (v,w),f in F.items():
        assert norm(sub(X[w],X[v]))==1 and dot(f,sub(X[w],X[v]))==Q(1,m)
        z[v]=add(z[v],f)
        if w in z:z[w]=sub(z[w],f)
        val+=dot(f,sub(Y[w],Y[v]))
    assert all(all(a==0 for a in p) for p in z.values())
    assert val/Q(len(F),m)>1+d["t"]/5

rng=random.Random(501)
nlay=nt=0
for m,r in ((3,1),(4,1),(5,1),(6,1),(4,2),(5,2)):
    for j in range(50):
        V,E=lift(m,r,j)
        if B["laplacian_gap_certificate"](V,[(u,v) for u,v,c in E],Q(1,6))[0]:break
    else:raise AssertionError("no exact finite lift spectral lower bound")
    d=build(V,E,m);F=d["targets"];M=d["max_selected"];L=d["leaf"]
    exact_work(d)
    cases=[[],list(F)[:M],list(F)[-M:],rng.sample(list(F),M)]
    if m>3:
        cases.append([next(iter(p.values())) for p in L.values()])
        cases.append([w for i,p in enumerate(L.values()) for w in p.values() if i%2==0][:M])
    for S in cases:
        X,T=place(d,S)
        for v in S:assert X[v]==F[v]
        for (v,w),q in T.items():assert norm(sub(X[w],X[v]))==q<1
        nlay+=1;nt+=len(T)
try:A["circuit_projection"]([1,1,1,-2],1)
except ValueError:pass
else:raise AssertionError("wrong total for circuit projection")
try:build(V,[(v,w,0) for v,w,c in E],m)
except ValueError:pass
else:raise AssertionError("improper port coloring accepted")
print("%d exact full polyhedral layouts; %d true unit edges; 6 spectral-certified bases, circuit lengths 3–6, partial/complete/circuit-color controls."%(nlay,nt))
