"""Author replay of TV #591, standard library only."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product

from marginal_anchor import (scopes,compile_tables,audit,extend,anchor_width,
    marker_counter,exclusive,tv,exclusive_tv_cap,nearest_grid)


def support_real():
    n,q,k=7,3,4
    W={(0,1,0,2,0,1,2):Q(2,7),(1,0,2,2,2,0,1):Q(3,7),
       (1,1,1,0,1,2,0):Q(2,7)}
    T=compile_tables(n,W,k)
    assert extend(n,k,T,q)[0]==W
    assert all(extend(n,k,T,q)[0]==W for _ in range(2))
    X,S=extend(n,k,T,q,verify=False)
    assert X==W and max(map(len,S))<=q and len(S)<=1+(2*q-1)*n
    return audit(n,k,T,cap=q),len(S)


def marker_upper():
    q=8;n=10;counts=(1,)*q
    W={}
    for a in range(q):
        word=(a,)+tuple(((a>> (i%3))&1)^((i//3+a)%2) for i in range(n-1))
        W[word]=Q(1,q)
    k=anchor_width(q,counts)
    assert k==5<q+1
    T=compile_tables(n,W,k)
    X,S=extend(n,k,T,q,denom=True,marker=0)
    assert X==W and max(map(len,S))==2
    return audit(n,k,T,denom=q),len(S)


def marker_lower():
    z=[]
    for counts in ((1,1),(3,3),(2,2,2,2),(1,)*8,(1,2,1,1,1,1,1),(6,1)):
        q=sum(counts)
        n,k,T,why=marker_counter(q,counts)
        assert k+1==anchor_width(q,counts)
        assert audit(n,k,T,cap=q,denom=q)
        if why=="conditioned exclusive":
            a=counts.index(max(counts));r=counts[a]
            assert n-1==r+1
            S=[T[(0,i)].get((a,1),0) for i in range(1,n)]
            assert sum(S)>T[(0,)][(a,)]
            # In the smallest r=1 case, zeros of the unconditional pair
            # already preclude joint ones even when x is not observed.
            for i in range(1,n):
                for j in range(i+1,n):
                    if k>=3:
                        assert not T[(0,i,j)].get((a,1,1))
                    else:
                        assert not T[(i,j)].get((1,1))
        else:
            assert (n-1)==q.bit_length()
            assert len(T[tuple(range(1,n))])==2**(k-1)+(q>2**(k-1))
        z.append((counts,k,why))
    return z


def exclusive_sharp():
    for q in range(2,8):
        n,k,T=exclusive(q)
        assert audit(n,k,T,cap=q,denom=q)
        assert all(T[(i,)][(1,)]==Q(1,q) for i in range(n))
        assert not any(T[(i,j)].get((1,1)) for i in range(n) for j in range(i+1,n))
        W1={tuple(int(i==j) for i in range(n)):Q(1,n) for j in range(n)}
        assert max(tv(T[S],W) for S,W in compile_tables(n,W1,k).items())==Q(1,n)
        if q==2:
            W2={tuple(int(i!=j) for i in range(n)):Q(1,2*n) for j in range(n)}
            Z=Counter({x:w/2 for x,w in W1.items()})+Counter(W2)
        else:
            Z={x:w*(1-Q(1,q*q)) for x,w in W1.items()}|{(1,)*n:Q(1,q*q)}
        B=compile_tables(n,Z,k)
        assert all(B[(i,)][(1,)]==Q(1,q) for i in range(n))
        assert max(tv(T[S],B[S]) for S in B)==exclusive_tv_cap(q,True)
        f=[Q(0),Q(q,n),Q(2,n)]+[Q(0)]*(n-2)
        assert max(f)==Q(q,n)
        if q>=3:
            assert all(f[L]<=Q(n-L,n) for L in range(n+1))
    return 6


def parity_trade():
    for d in range(1,6):
        n=d+1
        W,Z=({x:Q(1,2**d) for x in product((0,1),repeat=n) if sum(x)%2==i}
             for i in (0,1))
        assert compile_tables(n,W,d)==compile_tables(n,Z,d)
        assert W!=Z
    return 5


def small_grid():
    z={("a",):Q(520,1000),("b",):Q(10,1000),("c",):Q(470,1000)}
    w,t=nearest_grid(z,2)
    assert w=={("a",):Q(1,2),("c",):Q(1,2)} and t==Q(3,100)


if __name__=="__main__":
    print("sparse non-grid audit/query count",support_real())
    print("anchor positive audit/query count",marker_upper())
    print("anchored sharp counterexamples",marker_lower())
    print("exclusive TV cases and trade cases",exclusive_sharp(),parity_trade())
    small_grid()
    print("author replay passed")
