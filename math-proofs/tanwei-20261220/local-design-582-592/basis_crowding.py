"""Coordinate crowding around a tight design; exact finite incidence tools.

A block is encoded by a nonnegative bit mask. The dictionary-vector
coordinates may be exact rational numbers. Only the standard library is used.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product


def bits(mask):
    while mask:
        s=mask&-mask
        yield s
        mask^=s


def masks(v,k):
    return (sum(1<<i for i in I) for I in combinations(range(v),k))


def swap(mask,p,q):
    p,q=1<<p,1<<q
    return mask^(p|q) if bool(mask&p)!=bool(mask&q) else mask


def swapped(blocks,p,q):
    return {swap(b,p,q) for b in blocks}


def incidence(v,k,t,weighted):
    """Check exact normalized t-moments for explicitly weighted blocks."""
    from math import comb
    accum=Counter()
    for T,w in weighted.items():
        if not (0<T<1<<v and T.bit_count()==k and w>=0):
            return False
        if w:
            for I in combinations(tuple(bits(T)),t):
                accum[sum(I)]+=w
    return (len(accum)==comb(v,t) and
            set(accum.values())=={Q(comb(k,t),comb(v,t))})


def crowding(vectors):
    """Union of nonzero row indices and count of positive outside columns.

    Supply vectors corresponding to the positively weighted outside columns.
    The union larger than the count rules out an exact combination together
    with the reference basis; it is a necessary condition only.
    """
    V=tuple(tuple(x) for x in vectors)
    return frozenset(i for row in V for i,x in enumerate(row) if x),len(V)


def robust_caps(tau,mu,m,D=1):
    """Return (per-column cap a, total cap a) when fewer than s outsiders.

    tau is a certified whitened operator-norm error bound. mu is a positive
    lower bound for every nonzero coordinate of a unit outside vector in the
    reference basis. Here a is the usual design weight, scaled by 1/D.
    The required m<s, where s is the minimum coordinate support size, is
    geometric input and is not established by this function.
    """
    tau,mu=Q(tau),Q(mu)
    if tau<0 or not 0<mu<=1 or not (m>=0 and D>=1):
        raise ValueError("invalid error, coordinate floor, or counts")
    per=2*tau/(D*mu*mu)
    return per,m*per


WITT_NUM=(3,0,-1,0,3,8,15,24)


def witt_reference():
    """One labelled Steiner 4-(23,7,1) reference, as checked by replay."""
    seed=(0,1,3,12,15,21,22)
    units={a*a%23 for a in range(1,23)}
    return tuple(sorted({sum(1<<((a*i+b)%23) for i in seed)
                         for a in units for b in range(23)}))


def witt_num(T,W):
    """Unit dictionary-vector coordinates are these integers divided by 24."""
    return tuple(WITT_NUM[(T&S).bit_count()] for S in W)


def plane_prime(q):
    """Finite PG(2,q) control for prime q (not arbitrary prime-power q)."""
    from math import isqrt
    if q<2 or any(q%d==0 for d in range(2,isqrt(q)+1)):
        raise ValueError("q must be prime")
    P=tuple([(1,x,y) for x,y in product(range(q),repeat=2)]+
            [(0,1,x) for x in range(q)]+[(0,0,1)])
    return tuple(sorted(sum(1<<i for i,x in enumerate(P)
                            if sum(a*b for a,b in zip(x,c))%q==0)
                        for c in P))


def plane_num(T,L):
    """Divide by the plane order to obtain unit coordinates."""
    return tuple((T&S).bit_count()-1 for S in L)


def swap_mixture(W,p,q,theta):
    """Scale convex mixture of two labelled tight designs to total weight 1."""
    theta=Q(theta)
    if not 0<=theta<=1:
        raise ValueError("theta must be in [0,1]")
    D=len(W)
    V=swapped(W,p,q)
    return {B: Q((1-theta)*(B in W)+theta*(B in V),D)
            for B in sorted(set(W)|V)
            if (1-theta)*(B in W)+theta*(B in V)}


def classify_witt_130(weighted,W=None):
    """Audit named near-reference scope; return (pair,theta) or (None,0).

    The function rejects all invalid inputs, but claims no classification
    when more than 130 distinct positive outside blocks are supplied. A custom
    W must be a verified Steiner 4-(23,7,1) system.
    """
    W=witt_reference() if W is None else tuple(W)
    base=set(W)
    if any(w<0 or not 0<B<1<<23 or B.bit_count()!=7 for B,w in weighted.items()):
        raise ValueError("invalid weights or blocks")
    w={B:Q(x) for B,x in weighted.items() if x}
    new=set(w)-base
    if not new:
        if w!={B:Q(1,253) for B in W}:
            raise ValueError("not the reference measure")
        return None,Q(0)
    if len(new)>130:
        raise ValueError("outside the <=130 scope")
    T=min(new)
    nb=[B for B in W if (B^T).bit_count()==2]
    if len(nb)!=1:
        raise ValueError("no unique near-reference swap")
    p,q=tuple(u.bit_length()-1 for u in bits(T^nb[0]))
    theta=253*w[T]
    if w!=swap_mixture(W,p,q,theta):
        raise ValueError("not a one-swap mixture")
    return (p,q),theta


if __name__=="__main__":
    W=witt_reference()
    A=swap_mixture(W,0,1,Q(2,5))
    print("Witt mixture",classify_witt_130(A),"positive blocks",len(A))
    print("outside support",crowding(witt_num(T,W) for T in set(A)-set(W)))
