"""Author replay #566/A89. Needs A89, A83 and A87."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from contextlib import redirect_stdout
import io
import json
import sys
from bipartite_refresh import family,models,signed_ratio,_cli


def rank(M):
    A=[list(row) for row in M];r=0
    for j in range(len(A[0])):
        i=next((i for i in range(r,len(A)) if A[i][j]),None)
        if i is None:continue
        A[r],A[i]=A[i],A[r]
        for i in range(r+1,len(A)):
            if A[i][j]:
                t=A[i][j]/A[r][j]
                A[i][j:]=[x-t*y for x,y in zip(A[i][j:],A[r][j:])]
        r+=1
        if r==len(A):break
    return r


def word_oracle(C):
    D,mu=C["D"],C["mu"]
    @lru_cache(None)
    def p(w):
        if len(w)==1:return mu
        if len(w)==2:return mu*mu
        return p(w[:-1])*D[w[-3]][w[-2]][w[-1]]/(mu*mu)
    return p


def model_oracle(C,R):
    P,pi,L=R["P"],R["pi"],R["labels"]
    groups=[[i for i,b in enumerate(L) if a==b] for a in range(C["m"])]
    @lru_cache(None)
    def p(w):
        if len(w)==1:return tuple(pi[i] for i in groups[w[0]])
        return tuple(sum(x*P[i][j] for x,i in zip(p(w[:-1]),groups[w[-2]]))
                     for j in groups[w[-1]])
    return (lambda w:sum(p(w))),groups


def verify_models(C,Q,R,depth):
    p=word_oracle(C)
    count=0
    for i,model in enumerate([Q,R]):
        a,groups=model_oracle(C,model)
        pi,P=model["pi"],model["P"]
        size=[C["least_unrestricted"],C["least_reversible"]][i]
        assert size==len(pi)==len(P)==sum(map(len,groups)) and sum(pi)==1
        assert all(sum(row)==1 for row in P)
        assert [sum(pi[j]*P[j][k] for j in range(size)) for k in range(size)]==pi
        for j,k in product(range(size),repeat=2):
            assert P[j][k]>=C["t"]*pi[k]
            if i:assert pi[j]*P[j][k]==pi[k]*P[k][j]
        for n in range(1,depth+1):
            for w in product(range(C["m"]),repeat=n):
                assert p(w)==a(w);count+=1
    return count


def probes(C,R,g,l):
    m,k,t0=C["m"],C["k"],C["t"]
    P,pi,E=R["P"],R["pi"],R["labels"]
    _,G=model_oracle(C,R)
    probes=0
    for t,a,b,n in product([t0,t0-C["delta"]],[0,k],[1,k+1],[1,3,6,12]):
        word=[a,b]
        for _ in range(n-1):
            u=word[-2]
            word.append((u//k)*k+(u+1)%k)
        weights=[F(1)]*len(pi)
        for letter in reversed(word[1:]):
            weights=[sum((P[i][j]-t*pi[j])*weights[j] for j in G[letter])
                     for i in range(len(pi))]
        ratio=signed_ratio(k,g,l,t,n)
        d,ell,mu=C["d"],C["ell"],C["mu"]
        A=ell*g;delta=t0-t;v0=A+mu*delta;v1=F(1)
        for _ in range(n-1):
            v0,v1=(A+mu*delta)*v0+mu*d*delta*v1,v0+A*v1
        assert v0/v1==ratio
        if t==t0:assert ratio==A/n
        for i in G[a]:
            assert weights[i]==v0+v1*(R["predictors"][i][b]-ell)
        probes+=1
    return probes


def family_invariants(C):
    k,m,d,eta=C["k"],C["m"],C["d"],C["kappa"];s=d*d
    sig=C["Sigma"];T=C["terms"]
    for i,j in product(range(m),repeat=2):
        assert sum(c*v[i]*v[j] for c,v in T)==sig[i][j]+s
    assert all(sum(row)==0 for row in sig) and rank(sig)==m-1
    # Rational endpoint check for Γ, and strict robust CP edge inequality.
    z=C["ratio_cap"];delta=C["delta"];mu=C["mu"];R=k*k-1
    assert z*z>=mu*delta*(z+d)
    shift=2*d*z+z*z
    assert ((1+eta)*k*s+shift)*shift<((1-eta)*s/R)**2
    pairs=list(product(range(m),repeat=2));p=word_oracle(C)
    assert rank([[p(u+v) for v in pairs] for u in pairs])==m*m


def cli():
    prev=sys.stdin
    try:
        sys.stdin=io.StringIO('{"k":4,"gamma":"1/3","lambda":"1/2"}');s=io.StringIO()
        with redirect_stdout(s):_cli()
        j=json.loads(s.getvalue())
        assert j["least_reversible"]==128 and j["least_unrestricted"]==64 and j["t"]=="4/9"
    finally: sys.stdin=prev


if __name__=="__main__":
    W=T=0
    for k,g,l,L in [(2,F(2,5),F(1,3),3),(4,F(1,3),F(1,2),4)]:
        C,Q,R=models(k,g,l);family_invariants(C)
        W+=verify_models(C,Q,R,L)
        T+=probes(C,R,g,l)
    cli()
    print(f"PASSED #566/A89: {W} word probabilities and {T} signed probe tests; exact Hankel ranks 16, 64.")
