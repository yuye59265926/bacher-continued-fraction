"""Author replay for #573. Run with suffix_refresh.py adjacent."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from random import Random
from suffix_refresh import SuffixChain,tangent_table,extremal_direction,uniform_margin


def cut_direct(C,word,s):
    if not word:
        return F(1)
    result=F(0)
    for cuts in product((False,True),repeat=len(word)-1):
        v=F(1)
        lo=0
        for hi,b in enumerate(cuts+(True,),1):
            if b:
                v*=C.observed(word[lo:hi])
                lo=hi
        result+=(-(1-s))**sum(cuts)*v
    return result/s**(len(word)-1)


def word_model(word,pi,rows,s=F(1)):
    v=pi
    for b in word:
        nxt=defaultdict(F)
        for i,weight in v.items():
            for j,q in rows[i].items():
                if j[0][-1]==b:
                    nxt[j]+=weight*s*q
        if s<1:
            m=sum(v.values())*(1-s)
            for j,w in pi.items():
                if j[0][-1]==b:
                    nxt[j]+=m*w
        v=nxt
    return sum(v.values(),F(0))


def adaptive():
    p0=[F(11,20),F(2,5),F(11,20),F(1,5)]
    k,m=2,2
    C=SuffixChain(k,{x:(p,1-p) for x,p in zip(product(range(m),repeat=k),p0)})
    assert C.mu==(F(5,14),F(9,14))
    s=F(13,20)
    E,I=C.floor_data(s,(F(1,20),F(7,16)))
    assert min(min(v) for v in E.values())==F(27,3380)
    assert min(min(v) for v in I.values())==F(21,208)
    U=F(21,65)
    assert C.coefficients((1,1),0,s)[0]==U
    c1,c2=C.coefficients((0,1),1,s)
    assert c1==F(35,39) and c2==-F(98,507)
    assert -c2>U**2 and U-c2/U-c1==F(14,585)
    return C,s,(F(1,20),F(7,16))


def main():
    rng=Random(730031)
    cuts,hw,tangents=0,0,0
    for k,m in [(1,2),(2,2),(3,2),(4,2),(2,3)]:
        T={}
        for x in product(range(m),repeat=k):
            v=[rng.randrange(1,9) for _ in range(m)]
            T[x]=tuple(F(a,sum(v)) for a in v)
        mu=tuple(F(a+1,m*(m+1)//2) for a in range(m))
        for u in (None,mu):
            C=SuffixChain(k,T,u)
            for n in range(6):
                for w in product(range(m),repeat=n):
                    s=F(3,7) if n%2 else F(4,5)
                    assert cut_direct(C,w,s)==C.signed_probability(w,s)
                    cuts+=1
    print(cuts,"direct cut vs causal recursion exact identities")
    for k,mu in [(2,(F(1,3),F(2,3))),(3,(F(1,2),F(1,2))),
                 (2,(F(1,2),F(1,3),F(1,6)))]:
        a,g=extremal_direction(mu,k)
        eps=F(1,1000)
        T,p,delta=tangent_table(mu,k,g,eps)
        Cov=SuffixChain(k,T)
        assert Cov.mu==mu and all(Cov.prob[x]==v for x,v in p.items())
        assert Cov.relative_radius()<=eps
        tangents+=len(T)
        s,r=F(1,2),F(k-1,k)
        assert uniform_margin(k,min(mu),eps,s)>=0
        pi,rows=Cov.compile_hmm(s,r)
        for j,p in pi.items():
            assert sum(pi[i]*rows[i].get(j,0) for i in pi)==p
        for n in range(6):
            for w in product(range(len(mu)),repeat=n):
                assert word_model(w,pi,rows)==Cov.signed_probability(w,s)
                assert word_model(w,pi,rows,s)==Cov.observed(w)
                hw+=2
    C,s,r=adaptive()
    pi,rows=C.compile_hmm(s,r)
    for n in range(7):
        for w in product(range(2),repeat=n):
            assert word_model(w,pi,rows)==C.signed_probability(w,s)
            assert word_model(w,pi,rows,s)==C.observed(w)
            hw+=2
    print(hw,"residual/freshened HMM word identities, including adaptive floors")
    count=0
    for k,mu in [(2,(F(1,2),F(1,2))),(3,(F(1,4),F(3,4))),
                 (4,(F(1,3),F(2,3))),(5,(F(1,9),F(8,9)))]:
        a,g=extremal_direction(mu,k)
        eta=F(1,10000)
        eps=eta**k
        T,p,delta=tangent_table(mu,k,g,eps)
        C=SuffixChain(k,T)
        assert C.mu==mu and all(C.prob[x]==v for x,v in p.items())
        assert C.relative_radius()<=eps
        tangents+=len(T)
        critical=F((k-1)**(k-1),k**k)
        beta=2*(1-min(mu))
        # Exact rational comparison picks fixed strict sides of the leading constant.
        L=max(F(j,100) for j in range(1,401) if F(j,100)**k*critical < F(9,10)*beta)
        U=min(F(j,100) for j in range(1,401) if F(j,100)**k*critical > F(11,10)*beta)
        assert uniform_margin(k,min(mu),eps,U*eta)>0
        val=[F(1)]*k
        for N in range(k+1,300):
            val.append(val[-1]-(beta/L**k)*val[-k])
            if val[-1]<0:
                break
        else:
            raise AssertionError("no limit witness")
        w=(a,)*N
        q=C.signed_probability(w,L*eta)
        assert q<0
        count+=1
    # A general ternary direction (not restricted to f(x)h(b)).
    k,mu=2,(F(1,2),F(1,3),F(1,6))
    xs=tuple(product(range(3),repeat=k))
    g0={x:[F(rng.randrange(-12,13)) for _ in mu] for x in xs}
    g1={x:[g0[x][a]-sum(v*p for v,p in zip(g0[x],mu)) for a in range(3)] for x in xs}
    avg=[sum(mu[x[0]]*mu[x[1]]*g1[x][a] for x in xs) for a in range(3)]
    g2={x:[g1[x][a]-avg[a] for a in range(3)] for x in xs}
    scale=max(F(1),max(abs(v) for row in g2.values() for v in row))
    g={x:[v/scale for v in row] for x,row in g2.items()}
    assert any(g[x][0]*g[y][1]!=g[x][1]*g[y][0] for x in xs for y in xs)
    eps=F(1,40)
    table,pi,_=tangent_table(mu,k,g,eps)
    C=SuffixChain(k,table)
    assert C.mu==mu and all(C.prob[x]==v for x,v in pi.items())
    assert C.relative_radius()<=eps
    tangents+=len(table)
    print(tangents,"exact fixed-marginal table rows;",count,"near-critical upper/lower controls")
    # A boundary-observable Markov law with positive floors unavailable: q_t is absorbing.
    B=SuffixChain(1,{(0,):(F(3,4),F(1,4)),(1,):(F(1,4),F(3,4))})
    assert B.signed_probability((0,1),F(1,2))==0
    try:
        B.compile_hmm(F(1,2),F(1,20))
    except ValueError:
        pass
    else:
        raise AssertionError("this certificate should fail, but residual does exist")
    print("exact adaptive separation and endpoint nonconverse controls")


if __name__=="__main__":
    main()
