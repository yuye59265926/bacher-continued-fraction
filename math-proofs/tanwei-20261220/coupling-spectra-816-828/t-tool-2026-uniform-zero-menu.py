"""A348 | Exact rational block synthesis of uniform-marginal couplings.

center(blocks, bounds) accepts square raw H_i with H_i>=-1 and verified
spectral-norm bounds. It preserves every raw block as a block of C=m*M-J,
where M is doubly stochastic. Entry getter and rigorous upper bound on
m*rho are returned; require m>3*max block size and positive offblocks.
plan(sizes) supports exact length representation by a finite supplied
menu, not an impossibility oracle for other menus.
four_zero(m,z=None) uses the 13/15 menu and optionally keeps exactly z
zeros (default 4m). Python standard library only.
"""
from fractions import Fraction as F
from math import gcd
from functools import reduce, lru_cache
from heapq import heappush, heappop
from bisect import bisect_right


def square(H):
    A=tuple(tuple(F(x) for x in row) for row in H)
    if not A or any(len(row)!=len(A) for row in A):
        raise ValueError("nonempty square raw blocks required")
    return A


def _psd(A):
    B=[list(row) for row in A]
    while B:
        n=len(B)
        if any(B[i][i]<0 for i in range(n)):
            return False
        k=next((i for i in range(n) if B[i][i]>0),None)
        if k is None:
            return all(x==0 for row in B for x in row)
        P=[i for i in range(n) if i!=k]
        p=B[k][k]
        B=[[B[i][j]-B[i][k]*B[k][j]/p for j in P] for i in P]
    return True


@lru_cache(maxsize=128)
def _norm_bound(H,t):
    n=len(H)
    return t>=0 and _psd([[t*t*(i==j)-sum(u*v for u,v in zip(H[i],H[j]))
                          for j in range(n)] for i in range(n)])


def certify_norm(H,t):
    """Exact check of ||H||_2<=t, by rational PSD certificate arithmetic."""
    return _norm_bound(square(H),F(t))


def plan(sizes):
    """Return a measured residue menu (normalized gcd, first per residue, etc.)."""
    sizes=tuple(sizes)
    if not sizes or any(type(x) is not int or x<=0 for x in sizes):
        raise ValueError("positive integer sizes required")
    g=reduce(gcd,sizes)
    S=[x//g for x in sizes]
    a=min(S); ia=S.index(a)
    D=[None]*a; P=[None]*a
    D[0]=0; q=[(0,0)]
    while q:
        val,u=heappop(q)
        if val!=D[u]: continue
        for i,s in enumerate(S):
            v=(u+s)%a; w=val+s
            if D[v] is None or w<D[v]:
                D[v]=w; P[v]=(u,i); heappush(q,(w,v))
    assert all(x is not None for x in D)

    def counts(m):
        if type(m) is not int or m<0 or m%g: return None
        n=m//g; u=n%a
        if n<D[u]: return None
        out=[0]*len(S); out[ia]=(n-D[u])//a
        while u!=0:
            u,i=P[u]; out[i]+=1
        assert sum(x*y for x,y in zip(sizes,out))==m
        return tuple(out)
    return {"gcd":g,"apery":tuple(x*g for x in D),
            "conductor_normalized":max(D)-a+1,"counts":counts}


def center(blocks,bounds):
    H=[square(b) for b in blocks]
    t=[F(a) for a in bounds]
    if not H or len(H)!=len(t): raise ValueError("one bound per block required")
    if any(x< -1 for h in H for row in h for x in row):
        raise ValueError("raw entries must all be >=-1")
    if any(not _norm_bound(h,a) for h,a in zip(H,t)):
        raise ValueError("claimed raw norm bound fails")
    n=list(map(len,H)); m=sum(n); L=max(n)
    if m<=3*L: raise ValueError("requires m>3*max block size")
    off=[0]
    for a in n: off.append(off[-1]+a)
    w=[F(a,m) for a in n]
    d=[1-2*x for x in w]
    row=[[sum(a) for a in h] for h in H]
    col=[[sum(a) for a in zip(*h)] for h in H]
    c=[sum(a)/u for a,u in zip(row,n)]
    s=sum(a*q/b for a,q,b in zip(n,c,d))/(1+sum(x*x/b for x,b in zip(w,d)))
    alpha=[(q-F(a,m*m)*s)/b for q,a,b in zip(c,n,d)]
    # Exact row sums, column sums of the *pre-projection* matrix Y.
    R=[]; S=[]
    for i in range(len(n)):
        R.append(tuple(alpha[i]+(v-c[i])/(1-w[i]) for v in row[i]))
        S.append(tuple(alpha[i]+(v-c[i])/(1-w[i]) for v in col[i]))
    assert sum(map(sum,R))==s==sum(map(sum,S))
    # Largest column sum among the other blocks (top two blocks suffice).
    top=sorted(((max(S[i]),i) for i in range(len(n))),reverse=True)[:2]
    for i,r in enumerate(R):
        if max(r)+next(v for v,j in top if j!=i) >= m+s/m:
            raise ValueError("nonpositive off-block cell for this interpolation")

    def cell(i,j):
        if not(0<=i<m and 0<=j<m): raise IndexError("entry out of range")
        b=bisect_right(off,i)-1; a=bisect_right(off,j)-1
        x=i-off[b]; y=j-off[a]
        v=H[b][x][y] if a==b else -(R[b][x]+S[a][y])/m+s/(m*m)
        return (1+v)/m

    return {"m":m,"zero_count":sum(x==-1 for h in H for row in h for x in row),
            "scaled_rho_upper":max(t)/(1-F(3*L,m)),"entry":cell,
            "sizes":tuple(n)}


def four_zero_raw(n):
    if n not in (13,15): raise ValueError("13 or 15 required")
    D={0,1,3,9} if n==13 else {0,1,3,7}
    if n==13:
        return square([[F(11,9)*(1-((j-i)%13 in D))-1 for j in range(13)]
                       for i in range(13)])
    # Q=Z/2+ZG/6-J/5, G connects equal residues modulo 5.
    return square([[(-F(15,7))*(F((j-i)%15 in D,2)+
                     F(sum((j-i+5*k)%15 in D for k in range(3)),6)-F(1,5))
                    for j in range(15)] for i in range(15)])


def four_zero(m,z=None):
    counts=plan((13,15))["counts"](m)
    if counts is None: raise ValueError("m has no 13+15 representation")
    if z is None: z=4*m
    if type(z) is not int or not 0<=z<=4*m: raise ValueError("z outside [0,4m]")
    H=[]; left=4*m-z; T=F(15,7)
    for n,k in zip((13,15),counts):
        h=four_zero_raw(n)
        for _ in range(k):
            if left:
                a=[]
                for row in h:
                    line=[]
                    for x in row:
                        if x==-1 and left:
                            x+=F(1,m*n)
                            left-=1
                        line.append(x)
                    a.append(line)
                H.append(a)
            else:
                H.append(h)
    assert left==0
    # Any altered n-by-n block changed in norm by <= n/(m*n)=1/m.
    return center(H,[T+(F(1,m) if z<4*m else 0)]*len(H))


def almost_four(m,z=None):
    """7/13 menu: m>=84, up to 4*m-7*b zeros, b=(2*m)%13."""
    from math import isqrt
    if type(m) is not int or m<84: raise ValueError("requires integer m>=84")
    b=(2*m)%13; a=(m-7*b)//13
    assert 7*b+13*a==m and a>=0
    maximum=4*m-7*b
    if z is None: z=maximum
    if type(z) is not int or not 0<=z<=maximum:
        raise ValueError("z exceeds the supplied almost-four witness")
    u=1<<(m.bit_length()+4)
    sup=F(isqrt(3*u*u)+1,u)
    x=F(13)/(9+sup)
    T=13-9*x
    H=[]; left=maximum-z
    for n,p,q,offsets in ((7,b,F(7,5),{0,1,3}),(13,a,x,{0,1,3,9})):
        for _ in range(p):
            h=[]
            for i in range(n):
                row=[]
                for j in range(n):
                    v=q*(1-((j-i)%n in offsets))-1
                    if v==-1 and left:
                        v+=F(1,m*n)
                        left-=1
                    row.append(v)
                h.append(row)
            H.append(h)
    assert left==0
    return center(H,[T+(F(1,m) if z<maximum else 0)]*len(H))
