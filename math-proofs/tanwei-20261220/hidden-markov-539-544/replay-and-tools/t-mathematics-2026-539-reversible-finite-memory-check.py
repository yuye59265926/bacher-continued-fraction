"""Author replay for #539. Put A62 beside this file as
reversible_memory.py. Python standard library and exact rational arithmetic.
"""
from fractions import Fraction as Q
from itertools import product
from contextlib import redirect_stdout
from io import StringIO
import json
import sys

from reversible_memory import ReversibleMemory, main

A,B="A","B"
pi=[Q(1,3)]*3
labels=[A,A,B]
order2=[[Q(x,20) for x in row] for row in ((9,6,5),(6,4,10),(5,10,5))]
sharp=[[Q(x,50) for x in row] for row in ((26,12,12),(12,33,5),(12,5,33))]


def markov_tables(model,k,depth):
    words=[w for l in range(depth+1) for w in product(model.symbols,repeat=l)]
    comparisons=0
    for m in product(model.symbols,repeat=k):
        pm=model.prob(m)
        if not pm:
            continue
        for u,v in product(words,repeat=2):
            assert model.prob(u+m+v)*pm==model.prob(u+m)*model.prob(m+v)
            comparisons+=1
    return comparisons


def verify_witness(model,k):
    obs=model.witness(k)
    m=obs["middle"]
    p=obs["probability"]
    assert p==model.prob(m)>0
    mat=[[model.prob(u+m+v)/p for v in obs["future"]] for u in obs["past"]]
    d=mat[0][0]*mat[1][1]-mat[0][1]*mat[1][0]
    assert d!=0 and d==obs["conditional_minor"]
    assert obs["entropy_lower"]==p*d*d/(8*model.L)>0
    return obs


def grid():
    counts=[0,0,0,0]
    tables=witnesses=0
    for u,v,w in product(range(5),repeat=3):
        P=[[Q(x,10) for x in r] for r in ((10-u-v,u,v),(u,10-u-w,w),(v,w,10-v-w))]
        model=ReversibleMemory(P,pi,labels)
        # In three states A is fully observable iff its exit rates differ.
        if v==w:
            expected=0 if Q(v,10)==Q(1,3) and Q(v+w,10)==Q(2,3) else 1
        else:
            expected=2 if P[0][0]*P[1][1]==P[0][1]*P[1][0] else "infinite"
        assert model.order()==expected
        counts[3 if expected=="infinite" else expected]+=1
        if expected=="infinite":
            for k in (2,3,4,7,16):
                verify_witness(model,k)
                witnesses+=1
        else:
            tables+=markov_tables(model,expected,2)
    ex=ReversibleMemory(order2,pi,labels)
    assert ex.order()==2 and ex.prob((B,A,B))/ex.prob((B,A))==Q(5,12)
    assert ex.prob((A,A,B))/ex.prob((A,A))==Q(7,20)
    tables+=markov_tables(ex,2,3)
    return counts,tables,witnesses


def stochastic():
    # At least one symbol is supported on all three states, but C is not.
    e=[[Q(1,2),Q(1,2),0],[Q(1,3),0,Q(2,3)],[Q(1,4),Q(3,4),0]]
    m=ReversibleMemory(order2,pi,emissions=e)
    assert m.order()=="infinite"
    for k in (2,3,9,18):
        verify_witness(m,k)
    p=[[Q(x,9) for x in row] for row in ((5,1,3),(1,5,3),(3,3,3))]
    hidden_corr=ReversibleMemory(p,pi,[0,1,2])
    assert hidden_corr.order()==1
    iid=ReversibleMemory(p,pi,emissions=[[Q(1,3),Q(2,3)],[Q(1,3),Q(2,3)],[Q(2,3),Q(1,3)]])
    assert iid.order()==0
    assert markov_tables(iid,0,3)==225
    # Squaring produces PSD (possibly singular) reversible matrices.
    n=0
    for r,s in product(range(5),repeat=2):
        p=[[Q(x,10) for x in row] for row in ((10-r-s,r,s),(r,10-2*r,r),(s,r,10-s-r))]
        p2=[[sum(p[i][k]*p[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
        for mode in (dict(labels=labels),dict(emissions=e)):
            assert ReversibleMemory(p2,pi,**mode).order()!=2
            n+=1
    return n


def sharp_rate():
    m=ReversibleMemory(sharp,pi,labels)
    u,v=Q(21,25),Q(17,50)
    assert u*v==sharp[0][0]*sharp[1][1]-sharp[0][1]*sharp[1][0]
    assert u+v==sharp[0][0]+sharp[1][1]
    assert m.order()=="infinite" and m.ranks[A,A]==2 and m.L==1
    D=Q(7,50)**2/9  # det of the two fixed probe columns, squared, times det(diag(pi)|A)
    C=D*D/8
    n=0
    for k in range(2,65):
        w=m.witness(k)
        assert w["middle"]==(A,)*k
        p=w["probability"]
        assert u**(k-1)/3 <= p <= u**(k-1)
        assert w["conditional_minor"]*p*p==D*(u*v)**(k-1)
        assert w["entropy_lower"]>=C*(v*v/u)**(k-1)
        n+=1
    return n


def nonreversible():
    S=list(product((0,1),repeat=3))
    P=[[Q(1,4)+Q(a,2) if (va,vb)==(b,c) and d else
        Q(3,4)-Q(a,2) if (va,vb)==(b,c) else Q(0)
        for va,vb,d in S] for a,b,c in S]
    assert all(sum(row)==1 for row in P) and all(sum(col)==1 for col in zip(*P))
    try:
        ReversibleMemory(P,[Q(1,8)]*8,[s[-1] for s in S])
    except ValueError as exc:
        assert str(exc)=="detailed balance fails"
    else:
        raise AssertionError("accepted nonreversible matrix")
    # The last 3 bits equal the hidden triple and the next bit depends on its oldest bit.
    assert P[S.index((0,0,0))][S.index((0,0,1))]==Q(1,4)
    assert P[S.index((1,0,0))][S.index((0,0,1))]==Q(3,4)


def cli():
    argv=sys.argv
    try:
        for P,extra,expected in ((order2,[],2),(sharp,["--witness","8"],"infinite")):
            args={"P":[[str(x) for x in r] for r in P],"pi":list(map(str,pi)),"labels":labels}
            sys.argv=["reversible_memory.py",json.dumps(args),*extra]
            f=StringIO()
            with redirect_stdout(f):
                main()
            assert json.loads(f.getvalue())["order"]==expected
    finally:
        sys.argv=argv
    return 2


if __name__=="__main__":
    count,tables,witnesses=grid()
    print(f"{sum(count)} reversible models (order 0,1,2,infinite={count}); {tables} word factorizations; {witnesses} exact alternating minors")
    print(f"{stochastic()} PSD projection/emission audits; {sharp_rate()} sharp-rate rational exponent checks")
    nonreversible()
    print(f"1 exact nonreversible order-3 countercontrol; {cli()} CLI modes")
