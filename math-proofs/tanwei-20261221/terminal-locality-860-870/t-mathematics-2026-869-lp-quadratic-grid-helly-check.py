"""Author cold replay #869: A392 + A391/A390/A389/A387 in same directory."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import runpy,random

A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-lp-quartic-layout.py")))
build,place,h,C=(A[k] for k in ("build","place","h","C"))
add,sub,mul,dot,nn=(A[k] for k in ("plus","minus","scale","dot","norm_numer"))
rng=random.Random(527)
def exact_work(d):
    X={u:mul(d["s"],p) for u,p in d["Y"].items()}|d["targets"]
    f={v:(Q(0),Q(0)) for v in d["Y"]}; N=C(0)
    for u,v in d["spine"]:
        g=d["dual"][u,v]
        assert nn(sub(d["Y"][v],d["Y"][u]))==h
        assert dot(g,sub(d["Y"][v],d["Y"][u]))==1
        f[u]=add(f[u],g);f[v]=sub(f[v],g)
        N+=dot(g,sub(X[v],X[u]))
    for u,v in d["leaf"].items():
        g=mul(-1,d["load"][u])
        z=sub(d["base"][v],d["Y"][u])
        assert nn(z)==h and dot(g,z)==1
        f[u]=add(f[u],g)
        N+=dot(g,sub(X[v],X[u]))
    assert all(q==(0,0) for q in f.values())
    assert (N-Q(len(d["edges"]))*(1+d["t"]/2)).sign()>0

nr=nr_edges=0
for k,n,M in ((2,2,1),(3,2,4),(4,2,9)):
    d=build(k,n,M);exact_work(d)
    T=list(d["targets"])
    for S in ([],T[:M],rng.sample(T,M)):
        y,L=place(d,S)
        assert set(L)==set(d["edges"])
        for p in S:assert y[p]==d["targets"][p]
        for (u,v),nume in L.items():
            assert nn(sub(y[u],y[v]))==nume and (h-nume).sign()>0
        nr+=1;nr_edges+=len(L)

# Independent rational graphs: y is quartic-harmonic by equating signed cubic
# flux on each axis, even with unequal lengths/heterogeneous conductances.
def patch(x,L):
    j=x//L;t=x/L-j
    return {k:v for k,v in ((j-1,(1-t*t)/(1+t*t)),(j,2*t/(1+t*t))) if v}
count=0
for n in (4,6,9):
    domain=list(product(range(n),repeat=2))
    y={v:(Q(v[0]*(v[0]+1),17),Q(v[1]*(v[1]+1),23)) for v in domain}
    P={v:p for v,p in y.items() if any(a in (0,n-1) for a in v)}
    E=[];lam=Q(7,6)
    for i,j in domain:
        for k,w in enumerate(((i+1,j),(i,j+1))):
            if w in y:
                b=y[w][k]-y[i,j][k]
                E.append(((i,j),w,b/lam,b**-3))
    for L in (Q(1),Q(2),Q(5,2),Q(n),Q(n*2)):
        W={v:patch(Q(v[0]+v[1]),L) for v in y};X={}
        for v,R in W.items():
            for k in R:
                c=Q(1+(v[1]%3),4)
                p=y[v] if v in P else mul(c,y[v])
                X.setdefault(k,{})[v]=p
        C0=A["quartic_energy_audit"](E,P,y,W,X,lam**4)
        assert C0["lambda4"]==lam**4
        assert C0["local_ratio"]+C0["loss"]>=lam**4
        count+=1
try:
    A["projection"]([((Q(1),Q(0)),1),((Q(-1),Q(0)),0)])
except ValueError:pass
else:raise AssertionError("nonmatching straight projections accepted")
C0=A["C"](0,1)
assert (C0**3-Q(1,2)).sign()==0
assert (C0-Q(7937005259840997373,10**19)).sign()==1
assert (C0-Q(7937005259840997374,10**19)).sign()==-1
print("%d exact physical L4 layouts and %d unit-edge checks over Q(cuberoot(1/2)); %d independent quartic energy audits plus root and projection controls."%(nr,nr_edges,count))
