"""A351 | exact rational rectangular-uniform coupling construction.

raw_menu(m,n,r,z) returns rational blocks with z exact (-1) marks, and
their exact maximal row norm squared. Requires r>=2, n>=r*m and
0<=z<=r*m+min(m,n//(r+1)). No assumed symmetry.
center(blocks,bounds) takes exact nonnegative rational norm upper bounds on
uncentered blocks; returns exact probability entries (margins 1/m,1/n).
construct(m,n,r,z) provides both stages for m>9*(r+1)+1.
No files or modules beyond the standard library are needed.
"""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
from bisect import bisect_right


def _psd(A):
    A=[list(row) for row in A]
    while A:
        n=len(A)
        if any(A[i][i]<0 for i in range(n)): return False
        k=next((i for i in range(n) if A[i][i]>0),None)
        if k is None: return all(x==0 for row in A for x in row)
        ids=[i for i in range(n) if i!=k]
        A=[[A[i][j]-A[i][k]*A[k][j]/A[k][k] for j in ids] for i in ids]
    return True


@lru_cache(maxsize=128)
def _norm2_le(H,s):
    return s>=0 and _psd([[s*(i==j)-sum(a*b for a,b in zip(x,y))
                           for j,y in enumerate(H)] for i,x in enumerate(H)])


def norm2_le(H,s):
    """Norm squared upper certificate; H is a nonempty rectangular array."""
    H=_array(H)
    return _norm2_le(H,F(s))


def _array(H):
    H=tuple(tuple(F(a) for a in row) for row in H)
    if not H or not H[0] or any(len(row)!=len(H[0]) for row in H):
        raise ValueError("requires a nonempty rectangular block")
    return H


def envelope(m,n,r):
    if any(type(x) is not int for x in (m,n,r)) or m<1 or n<1 or r<2:
        raise ValueError("positive integers m,n and r>=2 required")
    return r*m+min(m,n//(r+1))


def raw_menu(m,n,r,z):
    cap=envelope(m,n,r)
    if n<r*m or type(z) is not int or not 0<=z<=cap:
        raise ValueError("outside proved raw menu")
    k=r+1; H=[]
    if z<=r*m:
        q,b=divmod(z,m)
        for i in range(m):
            H.append([[-1]*(q+(i<b))])
    else:
        h=z-r*m; a=m-h
        used=min(h,r*a)
        for i in range(a):
            j=min(r,used); used-=j
            w=j*k+(r-j)
            low=[F(x) for _ in range(j) for x in [-1]+[F(1,r)]*r]+[-1]*(r-j)
            block=[low]
            for g in range(j):
                row=[0]*w
                row[g*k:(g+1)*k]=[-1]*k
                block.append(row)
            H.append(block)
            h-=j
        assert used==0 and h>=0
        H.extend([[[-1]*k] for _ in range(h)])
    left=n-sum(len(h[0]) for h in H)
    assert left>=0
    a,b=divmod(left,len(H))
    for i,B in enumerate(H):
        for row in B:
            row.extend([0]*(a+(i<b)))
    # r>=2 ensures all empty rows in the low-budget branch receive padding.
    H=[_array(B) for B in H]
    assert sum(len(B) for B in H)==m and sum(len(B[0]) for B in H)==n
    assert sum(x==-1 for B in H for y in B for x in y)==z
    t2=max(sum(x*x for x in y) for B in H for y in B)
    for B in H:
        assert all(sum(a*b for a,b in zip(u,v))==0
                   for i,u in enumerate(B) for v in B[:i])
    return H,t2


def center(blocks,bounds):
    H=[_array(h) for h in blocks]
    if not H: raise ValueError("missing blocks")
    T=tuple(F(t) for t in bounds)
    if len(T)!=len(H) or min(T)<0:
        raise ValueError("one nonnegative norm bound per block")
    if any(x< -1 for B in H for row in B for x in row):
        raise ValueError("raw entries must be >=-1")
    if any(not _norm2_le(B,t*t) for B,t in zip(H,T)):
        raise ValueError("raw norm bound not verified")
    M=[len(B) for B in H]; N=[len(B[0]) for B in H]
    m,n=sum(M),sum(N)
    a=[F(u,m) for u in M]; b=[F(v,n) for v in N]
    alpha=F(3,2)*max(x+y for x,y in zip(a,b))
    if alpha>=1: raise ValueError("rectangular block projection estimate >=1")
    d=[1-x-y for x,y in zip(a,b)]
    rmeans=[[sum(row)/v for row in B] for B,v in zip(H,N)]
    cmeans=[[sum(col)/u for col in zip(*B)] for B,u in zip(H,M)]
    q=[sum(row)/u for row,u in zip(rmeans,M)]
    s=sum(u*v*w/e for u,v,w,e in zip(M,N,q,d))/(1+sum(x*y/e for x,y,e in zip(a,b,d)))
    means=[(w-s/(m*n))/e for w,e in zip(q,d)]
    R=[]; S=[]
    for u,v,aa,bb,c,mu,r,c0 in zip(M,N,a,b,q,means,rmeans,cmeans):
        R.append(tuple(v*(mu+(x-c)/(1-bb)) for x in r))
        S.append(tuple(u*(mu+(x-c)/(1-aa)) for x in c0))
    assert sum(map(sum,R))==s==sum(map(sum,S))
    top=sorted(((max(c)/m,j) for j,c in enumerate(S)),reverse=True)[:2]
    for i,row in enumerate(R):
        if max(row)/n+next(v for v,j in top if j!=i) >= 1+s/(m*n):
            raise ValueError("an off-block probability is nonpositive")
    RO=[0]; CO=[0]
    for u,v in zip(M,N):
        RO.append(RO[-1]+u); CO.append(CO[-1]+v)
    def entry(i,j):
        if not(0<=i<m and 0<=j<n): raise IndexError("entry out of range")
        l=bisect_right(RO,i)-1; k=bisect_right(CO,j)-1
        u=i-RO[l]; v=j-CO[k]
        w=H[l][u][v] if l==k else -R[l][u]/n-S[k][v]/m+s/(m*n)
        return (1+w)/(m*n)
    return {"m":m,"n":n,"entry":entry,"bound":max(T)/(1-alpha),
            "zero_count":sum(x==-1 for B in H for row in B for x in row),
            "sizes":tuple(zip(M,N)),"alpha":alpha}


def construct(m,n,r,z):
    if m<=9*(r+1)+1: raise ValueError("requires m>9*(r+1)+1")
    H,q=raw_menu(m,n,r,z)
    u=1<<(m.bit_length()+5)
    s=isqrt((q.numerator*u*u)//q.denominator)
    t=F(s,u) if F(s*s,u*u)==q else F(s+1,u)
    return center(H,[t]*len(H))


def exact_disjoint(m,n,d):
    """Exact optimum for exactly/at least d*m zeros if n>=d*m and m>=2."""
    if any(type(x) is not int for x in (m,n,d)) or m<2 or n<1 or d<0 or d*m>n:
        raise ValueError("requires m>=2, n>=1, d>=0 and n>=d*m")
    def entry(i,j):
        if not(0<=i<m and 0<=j<n): raise IndexError("entry out of range")
        if j>=d*m: return F(1,m*n)
        if j//d==i: return F(0)
        return F(1,n*(m-1))
    return {"m":m,"n":n,"entry":entry,"zero_count":d*m,
            "exact_bound_squared":F(d*m*m,(m-1)**2)}
