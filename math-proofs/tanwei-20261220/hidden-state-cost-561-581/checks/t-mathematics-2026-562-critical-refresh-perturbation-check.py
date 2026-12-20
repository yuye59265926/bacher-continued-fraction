"""Author replay #562/A85; graph CLI uses stdlib; adapters use A84 and A83."""
from fractions import Fraction as F
from itertools import product
from math import sqrt
from random import Random
from contextlib import redirect_stdout
import io
import json
import sys
from critical_jacobi import prepare, passes, coefficient, from_triples, _cli
from jacobi_walk import window


def enumerate_words(n,E,L):
    walks=[((j,),()) for j in range(n)]
    for _ in range(L):
        yield from walks
        walks=[(w+(j,),ids+(k,)) for w,ids in walks
               for k,(i,j,d,q) in enumerate(E) if i==w[-1]]


def local_oracle(P,k,L):
    B=[k if not g else g for g in P["gap"]];E=P["constraints"]
    ok=True;count=0
    for w,ids in enumerate_words(len(B),E,L):
        count+=1
        dia=[B[w[0]]]+[B[j]-E[i][2] for i,j in zip(ids,w[1:])]
        for a in range(len(w)):
            old,now=F(1),dia[a]
            ok=ok and now>=0
            for b in range(a+1,len(w)):
                old,now=now,dia[b]*now-E[ids[b-1]][3]*old
                ok=ok and now>=0
    return ok,count


def replays():
    rng=Random(11562);tests=words=0
    for beta in ([F(1,2),F(3,2),F(1,2)], [F(1,3),F(2,3),F(4,3),F(5,3)],
                 [F(1,2)]*3):
        for _ in range(6):
            E=[(i,j,F(rng.randint(1,8),7)) for i,j in product(range(len(beta)),repeat=2)
               if rng.randrange(3)==0]
            P=prepare(beta,E)
            for k,L in product([F(0),F(1,4),F(1),F(2),F(4),F(8)],range(1,6)):
                yes,n=local_oracle(P,k,L)
                words+=n
                assert passes(beta,E,k,L)==yes
                tests+=1
    return tests,words


def exact_orientation_and_cli():
    B=[F(1,2),F(3,2)]
    for E,k in [([(0,1,F(1))],F(1,2)), ([(1,0,F(1))],F(3,2))]:
        assert passes(B,E,k,2) and not passes(B,E,k-F(1,100),2)
        out=coefficient(B,E,16)
        assert out["lower"]<=k<=out["upper"] and out["regime"]=="linear"
    std=sys.stdin
    try:
        sys.stdin=io.StringIO('{"beta":["1/2","3/2"],"edges":[[1,0,1]],"L":4}')
        s=io.StringIO()
        with redirect_stdout(s):_cli()
        assert json.loads(s.getvalue())["regime"]=="linear"
    finally:sys.stdin=std


def binary(sign,eps):
    mu=[[F(1,4),F(3,4)],[F(3,4),F(1,4)]]
    def d(j,a,b):
        if j==a: return sign*(F(1,2) if b==a else -F(1,2))
        return -d(a,a,b)/3
    return [[[mu[j][a]*(mu[a][b]+eps*d(j,a,b))/2 for b in range(2)]
             for a in range(2)] for j in range(2)]


def irrational_linear_root(eps):
    # Exact all-path test from the two alternating diagonals and coupling.
    def yes(t):
        a=F(1,2)-t-eps/3
        b=F(3,2)-t-eps
        if min(a,b)<0:return False
        r=a*b-t*eps*F(4,3)
        return r>=0 and 3*r*r>=4*t*t*eps*eps
    lo,hi=F(0),F(1,2)
    for _ in range(45):
        t=(lo+hi)/2
        if yes(t):lo=t
        else:hi=t
    return lo,hi


def markov():
    b=F(1,2); e=F(1,100)
    B,E,_=from_triples(binary(-1,e),e)
    r=coefficient(B,E,32)
    assert r["regime"]=="sqrt" and r["lower"]**2<=2<=r["upper"]**2
    t=b+e-F(141421357,10**9)
    # Closed threshold b+eps - sqrt(2*eps); below it all walks pass.
    from jacobi_walk import from_triples as actual
    V,W,_=actual(binary(-1,e))
    assert window(V,W,t,64)["passed"]
    assert not window(V,W,t+F(1,1000),64)["passed"]
    B,E,_=from_triples(binary(1,e),e)
    r=coefficient(B,E,32)
    assert r["regime"]=="linear" and r["lower"]>1
    assert (r["lower"]-1)**2<=F(1,3)<=(r["upper"]-1)**2
    estimates=[]
    for eps in [F(1,100),F(1,1000),F(1,10000)]:
        lo,hi=irrational_linear_root(eps)
        V,W,_=actual(binary(1,eps))
        assert window(V,W,lo,16)["passed"]
        estimates.append(float((b-lo)/eps))
    assert abs(estimates[-1]-(1+1/sqrt(3)))<0.001
    return estimates


def flat():
    C=[[F(0),F(1,2),F(1,2)],[F(2,3),F(1,6),F(1,6)],[F(1,3)]*3]
    mu=[[F(1,6)+x/2 for x in r] for r in C]
    d=[[F(0)]*3,[F(0),F(1),-F(1)],[F(0),-F(3,2),F(3,2)]]
    e=F(1,100)
    D=[[[mu[j][a]*(mu[a][b]+(e*d[j][b] if a==0 else 0))/3 for b in range(3)]
         for a in range(3)] for j in range(3)]
    B,E,_=from_triples(D,e)
    r=coefficient(B,E,8)
    assert r["regime"]=="flat" and r["base"]==F(1,2) and r["upper"]==r["lower"]==0


if __name__=="__main__":
    t,w=replays();exact_orientation_and_cli();flat()
    print("PASSED #562/A85:",t,"coefficient decision tests with",w,"expanded walk matrices")
    print("Binary linear normalized losses:",markov())
