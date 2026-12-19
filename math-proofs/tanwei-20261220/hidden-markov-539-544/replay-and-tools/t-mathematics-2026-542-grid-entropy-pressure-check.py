"""Author exact rational replay for #542. Keep A62--65 in same directory
as reversible_memory.py, entropy_pressure.py, reflected_pressure.py,
and grid_pressure.py. This is not independent verification.
"""
from fractions import Fraction as Q
from itertools import product
from io import StringIO
from contextlib import redirect_stdout
import json
import sys
from unittest.mock import patch

from reversible_memory import ReversibleMemory
from reflected_pressure import ReflectedPressure
from grid_pressure import ConeResolvent, GridPressure, round_simplex, main, _solve


def models(name):
    if name in ("exact","zero"):
        M=((26,12,12),(12,33,5),(12,5,33)) if name=="exact" else ((9,6,5),(6,4,10),(5,10,5))
        return [[Q(x,50 if name=="exact" else 20) for x in row] for row in M],[Q(1,3)]*3,[0,0,1]
    if name=="crowd":
        A=((13,4),(4,11)); B=((11,4),(4,13))
        return [[Q(x,32) for x in row] for row in [A[0]+B[0],A[1]+B[1],B[0]+A[0],B[1]+A[1]]],[Q(1,4)]*4,[0,0,1,1]
    A=((2,3,3),(3,5,6),(3,6,9)); B=((20,2,2),(2,14,2),(2,2,10))
    return [[Q(x,32) for x in row] for row in [A[i]+B[i] for i in range(3)]+[B[i]+A[i] for i in range(3)]],[Q(1,6)]*6,[0,0,0,1,1,1]


def round_and_resolvent():
    n=0
    for den in range(3,17):
        for a in range(1,den):
            x=(Q(a,den),1-Q(a,den))
            for H in range(1,24):
                z=round_simplex(x,H)
                assert sum(z)==H and all(abs(Q(g,H)-v)<=Q(1,H) for v,g in zip(x,z))
                n+=1
    # K -> A^T K A for A=[[1,1],[0,-1/2]], a PSD map with negative entries.
    T=ConeResolvent([[1,0,0],[1,Q(-1,2),0],[1,-1,Q(1,4)]],[2])
    for s in (Q(1,8),Q(1,4),Q(1,2),Q(3,4),Q(1),Q(101,100),Q(6,5),Q(2)):
        assert T.above(s)==(s>1)
    l,h=T.bracket(30)
    assert l<=1<=h and h-l<Q(1,2**25)
    assert T.upper_by_power(Q(3,2),12) and not T.upper_by_power(Q(1),20)
    divisions=0
    for k in range(1,5):
        for seed in range(18):
            A=[[Q((13*i+11*j+7*i*j+seed)%17-8,2+i+j) for j in range(k)] for i in range(k)]
            v=[Q(j+seed,3+j) for j in range(k)]
            b=[sum(a*x for a,x in zip(row,v)) for row in A]
            out=_solve(A,b)
            assert out is None or out==v
            divisions+=1
    return n,8,divisions


def exact_rate():
    p,pi,a=models("exact")
    model=ReversibleMemory(p,pi,a)
    target=Q(289,2100)
    ret=[]
    for H in (64,128,256,512,1024):
        g=GridPressure(model,H)
        out=g.interval(26)
        assert out["rho_lower"]<=target<=out["rho_upper"]
        ret.append((H,out))
    assert abs(ret[-1][1]["rho_upper"]-ret[-1][1]["rho_lower"])<Q(1,100)
    zero=GridPressure(ReversibleMemory(*models("zero")),64).interval(4)
    assert zero["rho_lower"]==zero["rho_upper"]==0
    return ret


def path_and_operator():
    P,pi,labels=models("crowd")
    base=ReversibleMemory(P,pi,labels)
    g=GridPressure(base,128)
    def advance(a,b,row):
        return [sum(row[i]*P[j][k] for i,j in enumerate(g.ext.ids[a])) for k in g.ext.ids[b]]
    def d2(a,b):
        i,j=g.ext.ids[a]; k,l=g.ext.ids[b]
        return (P[i][k]*P[j][l]-P[i][l]*P[j][k])**2
    def trace(acc):
        return sum(v/g.ext.gram[a][0][0] for (a,_),v in zip(g.nodes,acc))
    acc=[g.ext.gram[a][0][0]/base.prob((a,))**3 for a,_ in g.nodes]
    pts=0
    for k in range(1,8):
        total=Q(0)
        for start,(a,n) in enumerate(g.nodes):
            for tail in product((0,1),repeat=k-1):
                row=[Q(x,g.H) for x in n]
                hat=Q(1)
                old=a
                state=start
                wedge=Q(1)
                for b in tail:
                    row=advance(old,b,row)
                    state,c,_=g.edges[state][b]
                    hat*=c
                    wedge*=d2(old,b)
                    old=b
                exact=sum(row)
                assert (1-g.eps)**(k-1)*exact<=hat<=(1+g.eps)**(k-1)*exact
                total+=wedge/(base.prob((a,))*hat)**3
                pts+=1
        assert trace(acc)==total
        acc=[sum(x*y for x,y in zip(row,acc)) for row in g.resolvent.B]
    a=ReflectedPressure(base).interval(10,128,24)
    b=g.interval(26)
    assert max(a["rho_lower"],b["rho_lower"])<=min(a["rho_upper"],b["rho_upper"])
    return pts,b,a


def high_and_cli():
    P,pi,lab=models("high")
    m=ReversibleMemory(P,pi,lab)
    audit=GridPressure(m,64)
    assert not all(d==1 for d in audit.resolvent.dims)
    assert m.ranks[0,0]==2 and len(m.basis[0])==3
    b=audit.interval(0)
    candidate=Q(1,2)
    assert all(piece.upper_by_power(candidate,40) for piece in audit.components)
    b["rho_upper"]=min(b["rho_upper"],candidate*(1+audit.eps)**3)
    a=ReflectedPressure(m).interval(8,128,24)
    assert max(a["rho_lower"],b["rho_lower"])<=min(a["rho_upper"],b["rho_upper"])
    P,pi,lab=models("exact")
    js=json.dumps(dict(P=[[str(x) for x in row] for row in P],pi=list(map(str,pi)),labels=lab))
    argv=sys.argv
    try:
        sys.argv=["grid_pressure.py","virtual.json","64","--steps","10"]
        out=StringIO()
        with patch("builtins.open",return_value=StringIO(js)),redirect_stdout(out):
            main()
        z=GridPressure(ReversibleMemory(P,pi,lab),64).interval(10)
        assert json.loads(out.getvalue())=={k:str(v) if isinstance(v,Q) else v for k,v in z.items()}
    finally:
        sys.argv=argv
    return b


def display(b):
    return b["grid_nodes"],b["linear_dimension"],float(b["rho_lower"]),float(b["rho_upper"])


if __name__=="__main__":
    v,s,d=round_and_resolvent()
    print(f"{v} exact roundings; {s} resolvent threshold checks; {d} exact eliminated systems")
    e=exact_rate()
    print("exact pressure controls",[(H,display(b)) for H,b in e],"; one finite zero")
    n,b,a=path_and_operator()
    print(f"{n} all-prefix probability controls; seven exact operator/word equalities")
    print("four-state grid interval",display(b),"; reflection",float(a["rho_lower"]),float(a["rho_upper"]))
    print("six-state singular/3D case",display(high_and_cli()),"; one CLI check")
