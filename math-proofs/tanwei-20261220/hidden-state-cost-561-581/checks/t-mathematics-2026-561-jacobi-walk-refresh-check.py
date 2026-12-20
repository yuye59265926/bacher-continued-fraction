"""Author replay #561. Needs A84 as jacobi_walk.py; adapter tests also use A83."""
from fractions import Fraction as F
from itertools import product
from math import pi
from random import Random
from contextlib import redirect_stdout
import io
import json
import sys
from jacobi_walk import window, bracket, margin_bound, from_triples, _cli


def allwalks(B,E,L):
    todo=[((i,),()) for i in range(len(B))]
    for _ in range(L):
        yield from todo
        todo=[(q+(j,),ids+(k,)) for q,ids in todo
              for k,(i,j,_) in enumerate(E) if q[-1]==i]


def psd(B,E,t,q,ids):
    # All principal determinants split into contiguous interval determinants.
    n=len(q)
    diagonal=[B[q[0]]-t]+[B[j]-E[k][2]-t for j,k in zip(q[1:],ids)]
    for a in range(n):
        older,old=F(1),diagonal[a]
        if old<0:return False
        for b in range(a+1,n):
            older,old=old,diagonal[b]*old-t*E[ids[b-1]][2]*older
            if old<0:return False
    return True


def generic():
    rng=Random(11561)
    tests=paths=0
    for m in [2,3,4]:
        for _ in range(7):
            B=[F(rng.randrange(1,10),6) for _ in range(m)]
            E=[(i,j,s) for i,j in product(range(m),repeat=2)
               for s in (B[j]*rng.randrange(1,5)/5,) if rng.randrange(3)]
            for t in [F(0),F(1,11),F(1,4),F(1,2),F(3,4),F(1)]:
                for L in range(1,6):
                    expected=True
                    for q,ids in allwalks(B,E,L):
                        paths+=1
                        expected=psd(B,E,t,q,ids) and expected
                    out=window(B,E,t,L)
                    assert out["passed"]==expected
                    if not expected:
                        assert not psd(B,E,t,out["vertices"],out["edge_ids"])
                    tests+=1
    return tests,paths


def zero_and_cli():
    B=[F(1)]*3;t=F(1,2)
    E=[(0,1,F(1,4)),(1,2,F(1,4))]
    assert window(B,E,t,2)["passed"]
    assert window(B,E,t,3)["obstruction"]=="zero prefix extended"
    out=window(B,E,t,3)
    assert out["vertices"]==[0,1,2] and out["edge_ids"]==[0,1]
    assert bracket(B,E,3)["error"]==0
    assert bracket([F(2,3)],[],8)["lower"]==F(2,3)
    prev=sys.stdin
    try:
        sys.stdin=io.StringIO('{"beta":[1,1,1],"edges":[[0,1,"1/4"],[1,2,"1/4"]],"L":3,"t":"1/2"}')
        s=io.StringIO()
        with redirect_stdout(s):_cli()
        assert json.loads(s.getvalue())==out
    finally: sys.stdin=prev


def actual_markov():
    S=[[F(1) if j==b else F(3,5) if (j-b)%5 in (1,4) else F(0)
        for b in range(5)] for j in range(5)]
    D=[[[F(1,5)*(F(1,25)+(S[j][b]-F(11,25))/275) for b in range(5)]
        for _ in range(5)] for j in range(5)]
    B,E,lab=from_triples(D)
    assert len(B)==25 and len(E)==50 and set(B)=={F(1)} and {s for a,b,s in E}=={F(1,25)}
    assert all(lab[i][1]==lab[j][0] for i,j,_ in E)
    assert window(B,E,F(16,25),48)["passed"]
    out=window(B,E,F(641,1000),48)
    assert not out["passed"] and not psd(B,E,F(641,1000),out["vertices"],out["edge_ids"])
    B=[F(1)];E=[(0,0,F(1,25))]
    results=[]
    for L in [16,32,64,128,256]:
        r=bracket(B,E,L,30);opt=F(16,25)
        assert r["lower"]<=opt<=r["upper"]
        d=(r["window_lower"]-opt)*L*L
        assert d>0
        results.append(float(d))
    assert abs(results[-1]-16*pi*pi/125)<0.014
    return results


def asymmetric():
    C=[[F(0),F(1,2),F(1,2)],[F(2,3),F(1,6),F(1,6)],[F(1,3)]*3]
    mu=[[F(1,6)+x/2 for x in r] for r in C]
    d=[[F(0)]*3,[F(0),F(1,100),-F(1,100)],[F(0),-F(3,200),F(3,200)]]
    D=[[[mu[j][a]*(mu[a][b]+(d[j][b] if a==0 else 0))/3 for b in range(3)]
         for a in range(3)] for j in range(3)]
    B,E,lab=from_triples(D)
    assert len(E)==2 and window(B,E,F(1,2),2)["passed"]
    bad=window(B,E,F(51,100),1)
    assert not bad["passed"] and [lab[k] for k in bad["vertices"]]==[(0,0)]
    assert bracket(B,E,2)["error"]==0


if __name__=="__main__":
    tests,paths=generic();zero_and_cli();asymmetric()
    print("PASSED #561/A84:",tests,"finite-window decisions,",paths,
          "independently expanded walk matrices")
    print("C5 scaled window errors:",actual_markov())
