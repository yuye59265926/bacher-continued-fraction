"""Author replay #563/A86. Optional polynomial checks use SymPy."""
from fractions import Fraction as F
from itertools import product
from random import Random
from contextlib import redirect_stdout
import io
import json
import sys
from refresh_core import extract, edges_of, polynomial, _cli


def gain(E,x,t,cycle):
    p=F(1)
    for k in cycle:
        i,j,s=E[k];p*=t*s/(x[i]*x[i])
    return p


def oracle(B,E,t,x):
    n=len(B);A=[[] for _ in B];reach=[{i} for i in range(n)]
    for k,(i,j,s) in enumerate(E):
        if x[i]*(B[j]-s-t-x[j])==t*s:
            A[i].append(k);reach[i].add(j)
    def cycles(a,i,seen,path):
        for e in A[i]:
            j=E[e][1]
            if j==a:yield path+[e]
            elif j not in seen:yield from cycles(a,j,seen|{j},path+[e])
    src={i for i in range(n) if x[i]==B[i]-t}
    snk={i for i in range(n) if not x[i]}
    for i in range(n):
        for C in cycles(i,i,{i},[]):
            v=gain(E,x,t,C)
            if v==1:return True
            if v<1:src.add(i)
            if v>1:snk.add(i)
    for k in range(n):
        for i in range(n):
            if k in reach[i]:reach[i]|=reach[k]
    return any(reach[i]&snk for i in src)


def value(a,t):
    v=F(0)
    for k in a:v=v*t+k
    return v


def verify_core(B,E,t,x,C):
    es=edges_of(C)
    assert all(x[i]*(B[j]-s-t-x[j])==t*s for k,(i,j,s) in enumerate(E) if k in es)
    def end(w,a):
        for e in w:
            i,j,_=E[e];assert i==a;a=j
        return a
    if C["kind"]=="neutral":
        w=C["cycle"];s=E[w[0]][0]
        assert end(w,s)==s and gain(E,x,t,w)==1
    else:
        u,v=C["source"],C["sink"]
        assert end(C["path"],u["vertex"])==v["vertex"]
        for a in [u,v]:
            i=a["vertex"];m=a["type"]
            if m=="cap":assert x[i]==B[i]-t
            elif m=="zero":assert x[i]==0
            else:
                w=a["cycle"];assert end(w,i)==i
                h=gain(E,x,t,w)
                assert (h<1 if m=="low" else h>1)
    P=polynomial(B,E,C)
    assert value(P,t)==0 and len(P)-1<=4*len(B)
    return P


def examples():
    t=F(1,4)
    B=[F(9,8),F(3,2)];E=[(0,0,F(1,4)),(1,1,F(1,2)),(0,1,F(2,3))]
    x=[F(1,2),F(1,4)]
    C=extract(B,E,t,x)
    assert C["kind"]=="bridge" and C["path"]==[2] and edges_of(C)=={0,1,2}
    P=verify_core(B,E,t,x,C)
    # Exact bigger-t feasible controls after every single edge deletion.
    for skip,xx in enumerate([[F(4,5),F(3,10)],[F(49,100),F(1,5)],[F(49,100),F(3,10)]]):
        F0=[e for k,e in enumerate(E) if k!=skip]
        assert extract(B,F0,t,x) is None
        extract(B,F0,t+F(1,1000),xx)
    pinB=[F(1,2)]*2;pinE=[(0,1,F(1,8))];pinX=[F(1,4),F(0)]
    C=extract(pinB,pinE,t,pinX)
    assert C["source"]["type"]=="cap" and C["sink"]["type"]=="zero"
    verify_core(pinB,pinE,t,pinX,C)
    C5=extract([1],[(0,0,F(1,25))],F(16,25),[F(4,25)])
    assert C5["kind"]=="neutral"
    verify_core([F(1)],[(0,0,F(1,25))],F(16,25),[F(4,25)],C5)
    assert polynomial([1],[(0,0,F(1,2))],C5)==[4,-12,1]
    prev=sys.stdin
    try:
        sys.stdin=io.StringIO('{"beta":["1/2","1/2"],"edges":[[0,1,"1/8"]],"t":"1/4","x":["1/4",0],"polynomial":true}')
        out=io.StringIO()
        with redirect_stdout(out):_cli()
        assert value(json.loads(out.getvalue())["polynomial"],t)==0
    finally:sys.stdin=prev
    return P


def generative():
    rng=Random(11563);t=F(1,3);count=ends=checked=0
    for n in range(2,8):
        for _ in range(30):
            x=[F(rng.randrange(0,5),6) for i in range(n)]
            b=[x[i]+t+F(rng.randrange(0,6),4) for i in range(n)]
            E=[]
            for i,j in product(range(n),repeat=2):
                if not x[i] or not rng.randrange(3):continue
                s=(b[j]-t-x[j])/(1+t/x[i])
                if rng.randrange(3)==0:s/=2
                if s:E.append((i,j,s))
            core=extract(b,E,t,x)
            assert bool(core)==oracle(b,E,t,x)
            if core:
                ends+=1
                if checked<32:
                    verify_core(b,E,t,x,core)
                    checked+=1
            count+=1
    return count,ends,checked


if __name__=="__main__":
    P=examples()
    a,b,c=generative()
    print(f"PASSED #563/A86: {a} exact graph comparisons, {b} critical, {c} additional resultant checks.")
    print("Irredundant two-cycle polynomial:",P)
