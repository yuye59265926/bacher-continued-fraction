"""Author replay #571/A94, standard library."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import io
import json
import sys
from contextlib import redirect_stdout
from renewal_endpoint import parameters,profiles,renewal_word,age_model,cubic_amplitude_ratio_squared,_cli


def hmm(R):
    P,pi,L=R["P"],R["pi"],R["labels"];N=len(pi)
    J=[[x for x in range(N) if L[x]==a] for a in range(2)]
    @lru_cache(None)
    def walk(w):
        if not w:return pi
        if len(w)==1:return [pi[x] for x in J[w[0]]]
        return [sum(u*P[x][y] for x,u in zip(J[w[-2]],walk(w[:-1])))
                for y in J[w[-1]]]
    return lambda w:sum(walk(w))


def refresh(q,t):
    @lru_cache(None)
    def p(w):
        if not w:return F(1)
        # Each cut removes one nonreset factor; use block weights instead.
        return (1-t)**(len(w)-1)*q(w)+sum(
               t*(1-t)**(len(w)-j-1)*p(w[:j])*q(w[j:]) for j in range(1,len(w)))
    return p


def de_refresh(p,t):
    @lru_cache(None)
    def raw(w):
        return p(w)-t*sum(raw(w[:j])*p(w[j:]) for j in range(1,len(w)))
    return lambda w:raw(w)/(1-t)**(len(w)-1) if w else F(1)


def rank(A):
    V=[list(r) for r in A];p=0
    for j in range(len(V[0])):
        i=next((i for i in range(p,len(V)) if V[i][j]),None)
        if i is None:continue
        V[i],V[p]=V[p],V[i]
        for i in range(p+1,len(V)):
            if V[i][j]:
                t=V[i][j]/V[p][j];V[i]=[x-t*y for x,y in zip(V[i],V[p])]
        p+=1
    return p


def test(K):
    C=parameters(K);p,q,d=profiles(K);N=100
    r=C["r"];assert p(K)-r*p(K-1)==C["hinge"]!=0
    for n in range(1,N+1):
        assert F(1,4)<d(n)<C["B"]
        assert q(n)>q(n+1)>0 and q(n)+q(n+2)>2*q(n+1)
        if n>=K:assert p(n+1)==r*p(n)
    g=lambda n:p(n)-p(n+1)
    assert rank([[g(i+j) for j in range(K+1)] for i in range(K+1)])==K+1
    a,b=renewal_word(p),renewal_word(q)
    u,v,w=hmm(age_model(K)),refresh(b,F(1,2)),de_refresh(a,F(1,2))
    ans=0
    for n in range(1,9):
        for s in product(range(2),repeat=n):
            assert a(s)==u(s)==v(s)==a(s[::-1]) and a(s)>0
            assert b(s)==w(s) and b(s)>0
            ans+=1
    return ans


def cli():
    prev=sys.stdin
    try:
        sys.stdin=io.StringIO('{"order":4,"sample":8}')
        out=io.StringIO()
        with redirect_stdout(out):_cli()
        r=json.loads(out.getvalue())
        assert r["parameters"]["threshold"]=="1/2" and len(r["model"]["P"])==5
    finally:sys.stdin=prev


if __name__=="__main__":
    b=[test(K) for K in range(4,8)];cli()
    A=[cubic_amplitude_ratio_squared(a,c) for a,c in product(
        [F(101,100),F(2),F(7)],[-F(3,5),F(0),F(3,5),F(99,100)])]
    assert all(v>1 for v in A)
    print("PASSED #571/A94:",sum(b),"word blocks, 400 tail coefficients, exact Hankel ranks 5,6,7,8, and 12 cubic tests.")
