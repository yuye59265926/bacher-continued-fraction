"""Author replay for TV #585; placed beside johnson_prune.py."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import comb, prod

from johnson_prune import (c, solve, slice_kernel, face_bounds, witt_tolerance,
                          masks, witt_sevens, witt_core, codim_one_mass,
                          close_primes)


def test_design():
    S=witt_sevens()
    z=(1<<23)-1
    I=tuple(masks(23,4))
    assert len(S)==253 and len(I)==8855
    assert all(sum((A&B)==A for B in S)==1 for A in I)
    counts=Counter((A&B).bit_count() for A,B in combinations(S,2))
    assert set(counts)=={1,3}
    I=tuple(masks(23,5))
    cover=Counter(sum(not (A&B) for B in S) for A in I)
    assert cover=={32:5313,33:28336}
    W=tuple(z^A for A in S)
    V=next(A for A in masks(23,7) if A not in S)
    assert witt_core(S)==(S,None)
    assert witt_core(S+(V,))==(S,V)
    try:
        witt_core(S[1:]+(V,))
    except ValueError:
        pass
    else:
        raise AssertionError("one replacement must lose the core")
    P=slice_kernel(23,7,2)
    h=Q(253,24)
    assert [P[t]/h for t in range(8)]==[3,0,-1,0,3,8,15,24]
    assert sum((P[(V&A).bit_count()]/h)**2 for A in S)==576
    return W,z^V,counts,cover


def direct_kernel_check(m,k,e):
    E=tuple(masks(m,e))
    a=(1<<k)-1
    q=lambda i:Q(c(k,i),c(m,i))
    sol=solve([[q((I|J).bit_count()) for J in E] for I in E],
              [(I&a)==I for I in E])
    K=slice_kernel(m,k,e)
    assert all(K[(a&b).bit_count()]==sum(x for I,x in zip(E,sol) if I&b==I)
               for b in masks(m,k))
    return len(tuple(masks(m,k)))


def test_extra_branch():
    assert codim_one_mass([256])==Q(32,35)
    eta,de=witt_tolerance()
    assert eta==Q(1,100000) and de==Q(12,570612237755)
    triples=tuple(codim_one_mass((Q(s,t),Q(t,s),s*t))
                  for s,t in combinations_with_replacement((3,8,15),2))
    assert triples==(Q(97,275),Q(8,13),Q(67217,80707),
                     Q(222,275),Q(64,69),Q(2041,2075))
    assert min(abs(1-m) for m in triples)==Q(34,2075)
    population=tuple(codim_one_mass([1]*a+([j*j] if j else []))
                     for a in range(3,24) for j in (0,3,8,15))
    assert min(abs(1-m) for m in population)==Q(2,275)
    assert (576-(15+eta)**2)/280**2>Q(1,225)
    assert 96*eta+170*eta**2+eta/24<Q(1,225)
    assert 16*6*eta+2*eta<1 and eta<Q(1,1024)
    assert (15+eta)**2/256<1-eta
    return len(triples)+len(population)


def test_faces(W,V):
    # Exact low faces + an extra real 16-local empty-mask spike, a smaller
    # block's tiny empty value, and a nonzero one-flip value on an old block.
    # In these faces the exact large-block baseline alone represents H.
    m,k,e=23,7,2
    delta=Q(1,50_000_000_000)
    a=delta/(10*253)
    small=W[0]-(W[0]&-W[0])
    s=W[1]&-W[1]
    observed, rank_base, all_base = Counter(),Counter(),Counter()
    for j in range(2*e+1):
        q=Q(c(k,j),c(m,j))
        for Y in masks(m,j):
            exact=Q(sum(not Y&S for S in W),253)
            assert exact==q
            g=exact + a*(not Y&V)
            g0=g+a*(not Y&small)
            f=g0+a*(Y&W[1]==s)
            assert 0<=f-q<=delta*q and g<=g0<=f
            observed[j]+=f
            rank_base[j]+=g
            all_base[j]+=g0
    for j in range(1,2*e+1):
        Dj=observed[j]-c(k,j)*observed[0]
        assert 0<=observed[j]-all_base[j]<=Dj<=2*c(k,j)*delta
    L,y,_=face_bounds(m,k,e)
    tau=L*delta/y
    assert 24*tau/(1-tau)<=witt_tolerance()[0]
    assert a <= (24* tau/(1-tau))/(Q(253,24)*(1-24*tau/(1-tau))**2)
    return sum(c(m,j) for j in range(2*e+1))


def test_budget():
    p=close_primes(23,10_000_000)
    assert (p[0],p[-1])==(10000019,10000453)
    P,U=p[0],p[-1]
    L=min(255*P**16,P**17)
    assert 254*U**16+1 < L
    return p


if __name__=="__main__":
    W,V,inter,cover=test_design()
    c0=sum(direct_kernel_check(*x) for x in [(7,3,1),(10,4,2)])
    assert set(slice_kernel(14,6,3).values()).isdisjoint({0})
    c1=test_extra_branch()
    c2=test_faces(W,V)
    print("pair intersections",dict(sorted(inter.items())))
    print("8855 distinct quadruples; five-set coverage",dict(sorted(cover.items())))
    print(c0,"full-matrix kernel comparisons;",c1,"codimension-one mass cases;",c2,"visible faces")
    print("23 primes", test_budget())
    print("author replay passed")
