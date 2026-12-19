"""Author replay for #540. Put A62 and A63 beside this file under
reversible_memory.py and entropy_pressure.py. All asserted bounds are exact.
"""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from io import StringIO
from itertools import product
import json
import sys
from unittest.mock import patch

from reversible_memory import ReversibleMemory
from entropy_pressure import PressureAudit, floor_root_grid, main

labels=(0,0,1,1)
pi=[Q(1,4)]*4


def matrix(hetero=False):
    A=((13,4),(4,11))
    B=((9,6),(6,11)) if hetero else ((11,4),(4,13))
    return [[Q(x,32) for x in row] for row in [A[0]+B[0],A[1]+B[1],B[0]+A[0],B[1]+A[1]]]


def direct_det(P,a,b):
    return P[2*a][2*b]*P[2*a+1][2*b+1]-P[2*a][2*b+1]*P[2*a+1][2*b]


def by_words(P,M,k):
    ans={}
    for w in product((0,1),repeat=k):
        v=Q(1)
        for a,b in zip(w,w[1:]):
            v*=direct_det(P,a,b)**2
        p=M.prob(w)
        ans[w]=v/p**3
    return ans


def exact_tables():
    n=joins=intervals=0
    for hetero in (False,True):
        P=matrix(hetero)
        m=ReversibleMemory(P,pi,labels)
        assert m.order()=="infinite"
        a=PressureAudit(m)
        for i,j in product((0,1),repeat=2):
            assert a.det_square[i,j]==direct_det(P,i,j)**2
        by={k:by_words(P,m,k) for k in range(1,9)}
        for k,tab in by.items():
            assert list(tab.values())==list(a.terms(k))
            n+=len(tab)
            s=sum(tab.values())
            for bits in (35,80,128):
                r=a.interval(k,bits,40)
                assert r["sum_lower"]<=s<=r["sum_upper"]
                assert r["rho_lower"]**k<=a.join_lo*s
                assert r["rho_upper"]==1 or r["rho_upper"]**k>=a.join_hi*s
                intervals+=1
        for j in range(1,8):
            for k in range(1,9-j):
                for v,w in product(by[j],by[k]):
                    direct=by[j+k][v+w]
                    f=by[j][v]*by[k][w]
                    assert a.join_lo*f<=direct<=a.join_hi*f
                    joins+=1
    return n,joins,intervals


def crowd():
    p=matrix()
    m=ReversibleMemory(p,pi,labels)
    D=Q(127,1024)
    lower=2*D*D/Q(17,32)**3
    solo=D*D/Q(15,32)**3
    assert lower==Q(16129,78608)>Q(16129,108000)==solo
    n=0
    for k in range(1,10):
        tab=by_words(p,m,k)
        for term in tab.values():
            assert 8*(lower/2)**(k-1)<=term<=8*solo**(k-1)
            n+=1
        assert sum(tab.values())>=16*lower**(k-1)
    return n,lower,solo


def roots_and_cli():
    n=0
    for x,k,b in product((Q(0),Q(1,3),Q(7,2),Q(25,9),Q(1),Q(1,10**6),Q(10**6)),
                         range(1,11),range(0,12)):
        D=1<<b
        q=floor_root_grid(x,k,b)
        assert Q(q,D)**k<=x<Q(q+1,D)**k
        n+=1
    p=matrix()
    data=json.dumps(dict(P=[[str(x) for x in row] for row in p],pi=list(map(str,pi)),labels=labels))
    old=sys.argv
    try:
        sys.argv=["entropy_pressure.py","virtual.json","5","--bits","90","--root-bits","20"]
        buf=StringIO()
        with patch("builtins.open",return_value=StringIO(data)),redirect_stdout(buf):
            main()
        actual=json.loads(buf.getvalue())
        expected=PressureAudit(ReversibleMemory(p,pi,labels)).interval(5,90,20)
        assert actual=={a:str(x) for a,x in expected.items()}
    finally:
        sys.argv=old
    return n


if __name__=="__main__":
    s,j,b=exact_tables()
    n,lower,solo=crowd()
    print(f"{s} exact word weights; {j} concatenation bounds; {b} rounded intervals")
    print(f"{n} crowd-vs-solo checks; pressure >= {lower} > solo <= {solo}")
    print(f"{roots_and_cli()} dyadic-root checks; one CLI replay")
    audit=PressureAudit(ReversibleMemory(matrix(),pi,labels))
    ans=audit.interval(11,128,24)
    print("k=11 certified root base interval",ans["rho_lower"],ans["rho_upper"])
