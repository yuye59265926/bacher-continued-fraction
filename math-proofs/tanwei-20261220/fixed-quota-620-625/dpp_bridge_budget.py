"""A145: exact predictable count-variance ledger and fair-bit testing benchmark.

Requires A143 dpp_color_inspect.py for the DPP ledger. Fair-bit TV routines
use exact rational masses and also cover an arbitrary integer quota.
"""
from fractions import Fraction as F
from math import comb
from dpp_color_inspect import palm_pattern,color_stats,det


def _matrix_sum(A,B):
    return tuple(tuple(x+y for x,y in zip(a,b)) for a,b in zip(A,B))


def predictable_ledger(kernel,colors,states,quota=None):
    """Exact branch-by-branch ledger on a specified positive-probability path.

    Returns full per-step (mean, covariance, predictable bracket, covariance
    martingale residue), and optional Gaussian-bridge determinant/quadratic
    parameters for the last predictable covariance. No hidden chance bounds.
    """
    K=tuple(tuple(map(F,row)) for row in kernel)
    C=tuple(tuple(row) for row in colors)
    u,V=color_stats(K,C)
    n=len(C)
    B=tuple(tuple(F(0) for _ in range(n)) for _ in range(n))
    rows=[]
    seen=set()
    for i,bit in states:
        if i in seen or bit not in (0,1):
            raise ValueError("invalid or repeated observation")
        seen.add(i)
        old,_=color_stats(K,C)
        p=K[i][i]
        if not 0<=p<=1:
            raise ValueError("invalid marginal")
        Q=tuple(tuple(F(0) for _ in range(n)) for _ in range(n))
        for a,w in [(0,1-p),(1,p)]:
            if not w:
                continue
            H,pp,_=palm_pattern(K,[(i,a)])
            m,S=color_stats(H,C)
            h=tuple(x-y for x,y in zip(m,old))
            Q=_matrix_sum(Q,tuple(tuple(w*x*y for y in h) for x in h))
            if bit==a:
                Knext,mm,SS=H,m,S
        if (bit==1 and p==0) or (bit==0 and p==1):
            raise ValueError("impossible observation")
        K=Knext
        B=_matrix_sum(B,Q)
        D=tuple(tuple(x+y-z for x,y,z in zip(a,b,c)) for a,b,c in zip(SS,B,V))
        rows.append((mm,SS,B,D))
    out=None
    if quota is not None:
        c=tuple(map(F,quota))
        if len(c)!=n:
            raise ValueError("quota dimension differs")
        m=rows[-1][0] if rows else u
        S=tuple(tuple(x-y for x,y in zip(a,b)) for a,b in zip(V,B))
        if any(det([list(x[:j]) for x in S[:j]])<=0 for j in range(1,n+1)):
            raise ValueError("predictable remaining covariance must be positive definite")
        d=det(S)
        z=[x-y for x,y in zip(c,m)]
        ext=[list(a)+[x] for a,x in zip(S,z)]+[z+[F(0)]]
        out=(det(V)/d,-det(ext)/(2*d))
    return tuple(rows),out


def _choose(n,k):
    return comb(n,k) if 0<=k<=n else 0


def _ratio(n,k,r,j):
    return F((1<<r)*_choose(n-r,k-j),comb(n,k))


def fair_tv(n,k,r):
    """Exact fixed-length TV: iid fair bits vs uniformly conditioned quota."""
    if not 0<=r<=n or not 0<=k<=n:
        raise ValueError("invalid quota or length")
    den=comb(n,k)
    return sum(abs(F(comb(r,j),1<<r)-F(comb(r,j)*_choose(n-r,k-j),den))
               for j in range(r+1))/2


def two_stage_fair(n,k,first,second,continue_counts):
    """Exact reference mean inspections and full transcript TV."""
    S=frozenset(continue_counts)
    m=second-first
    if not 0<=first<=second<=n or not 0<=k<=n or any(not 0<=a<=first for a in S):
        raise ValueError("invalid quota, lengths, or continuation rule")
    P=[F(comb(first,j),1<<first) for j in range(first+1)]
    U=[F(comb(m,j),1<<m) for j in range(m+1)]
    R=[_ratio(n,k,second,j) for j in range(second+1)]
    p=sum(P[j] for j in S)
    tv=F(0)
    for j,w in enumerate(P):
        TV=abs(_ratio(n,k,first,j)-1) if j not in S else sum(
            u*abs(R[j+i]-1) for i,u in enumerate(U))
        tv+=w*TV
    return F(first)+m*p,tv/2


def blind_best(n,k,cap,mean):
    """Exact best TV over independent random lengths <=cap at this mean.

    The chosen blind length is recorded in the transcript; works by upper
    concave hull of the fixed-length TVs. Returns optimum, endpoints.
    """
    m=F(mean)
    if not 0<=m<=cap<=n:
        raise ValueError("invalid budget")
    H=[]
    for r in range(cap+1):
        v=fair_tv(n,k,r)
        while len(H)>=2:
            a,x=H[-2]; b,y=H[-1]
            if (y-x)*(r-b)>(v-y)*(b-a):
                break
            H.pop()
        H.append((r,v))
    if len(H)==1:
        return H[0][1],0,0
    for (a,x),(b,y) in zip(H,H[1:]):
        if a<=m<=b:
            return x+(y-x)*(m-a)/(b-a),a,b
    raise ArithmeticError("unreachable")
