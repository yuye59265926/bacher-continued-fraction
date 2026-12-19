"""Author exact replay for #544. Put A67 next to
reset_memory.py (A66), reversible_memory.py (A62), all standard library.
"""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from io import StringIO
from itertools import product
import json
import sys
from unittest.mock import patch
from twisted_memory import build,inertia,main,twisted_audit,verify
from reset_memory import _det,audit


def prob(P,pi,labels,w):
    if not w:
        return Q(1)
    v=[z if a==w[0] else Q(0) for z,a in zip(pi,labels)]
    for a in w[1:]:
        v=[sum(p*x for p,x in zip(col,v)) if b==a else Q(0)
           for col,b in zip(zip(*P),labels)]
    return sum(v)


def constructions():
    checks=audits=0
    for k in range(2,14):
        P,pi,labels,tau=build(k)
        verify(P,pi,labels,tau)
        assert len(P)==k+1 and len([i for i,j in enumerate(tau) if i<j])==(k-1)//2
        assert all(min(row)>0 for row in P) and all(sum(col)==1 for col in zip(*P))
        assert _det(P)!=0
        expected=audit(P)
        assert expected["order"]==k and expected["hankel_minor"]!=0
        if k<=9:
            got=twisted_audit(P,pi,labels,tau)
            assert got["order"]==k
            assert got["raw_dimensions"]==[k,1]
            assert got["quotient_signatures"]==[(k-(k-1)//2,(k-1)//2),(1,0)]
            assert got["filtration"][-1]==0 and len(got["filtration"])==k
            assert got["finite_bound"]>=k
            audits+=1
        if k>=3:
            assert any(P[i][j]!=P[j][i] for i in range(k+1) for j in range(k+1))
        for w in product((0,1),repeat=6):
            assert prob(P,pi,labels,w)==prob(P,pi,labels,w[::-1])
            checks+=1
    return checks,audits


def radical():
    r=(1,0,3,2,4)
    u=(Q(101,100),Q(1),Q(99,100),Q(1))
    A=[[Q(17,80)*u[i]*u[r[j]] for j in range(4)] for i in range(4)]
    l=[1-sum(col) for col in zip(*A)]
    P=[row+[1-sum(row)] for row in A]+[l+[1-sum(l)]]
    got=twisted_audit(P,[Q(1,5)]*5,[0,0,0,0,1],r)
    assert got["raw_dimensions"]==[2,1]
    assert got["quotient_signatures"]==[(1,0),(1,0)]
    assert got["exterior_signature"]==(0,0) and got["order"]==1
    assert audit(P)["order"]==1
    return P,r


def other():
    assert inertia([[Q(0),Q(1)],[Q(1),Q(0)]])==(1,1,0)
    assert inertia([[Q(1),Q(2),Q(0)],[Q(2),Q(4),Q(0)],[Q(0),Q(0),Q(-1)]])==(1,1,1)
    # The diagonal-dominant positive model has a full nonvanishing exterior block.
    P=[[Q(x,50) for x in row] for row in ((26,12,12),(12,33,5),(12,5,33))]
    inf=twisted_audit(P,[Q(1,3)]*3,[0,0,1],[0,1,2])
    assert inf["order"]=="infinite" and inf["filtration"]==[1,1]
    try:
        twisted_audit(P,[Q(1,3)]*3,[0,0,1],[1,0,2])
    except ValueError:
        pass
    else:
        raise AssertionError("invalid involutory balance was not rejected")
    old=sys.argv
    try:
        sys.argv=["twisted_memory.py","build","5"]
        f=StringIO()
        with redirect_stdout(f):
            main()
        assert json.loads(f.getvalue())["audit"]["order"]==5
        P,r=radical()
        payload=dict(P=[[str(x) for x in row] for row in P],
                     pi=["1/5"]*5,labels=[0,0,0,0,1],tau=r)
        sys.argv=["twisted_memory.py","audit","virtual.model"]
        f=StringIO()
        with patch("builtins.open",return_value=StringIO(json.dumps(payload))),redirect_stdout(f):
            main()
        assert json.loads(f.getvalue())["order"]==1
    finally:
        sys.argv=old
    return 2


if __name__=="__main__":
    n,a=constructions()
    print(f"12 minimum-swap positive constructions, {a} exterior audits, {n} observed reversal tests")
    print("one observable-radical control; one infinite-order control; two inertia controls")
    print(f"{other()} CLI cases")
