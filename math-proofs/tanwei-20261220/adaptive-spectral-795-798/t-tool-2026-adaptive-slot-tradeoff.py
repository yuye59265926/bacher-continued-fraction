"""A321: global fixed-slot tradeoff for resonant real rank-one spectra.
Standard library. recover_two_fixed uses A320 (same directory).
Complete syntactic frame certificate is exact; Decimal witness is numerical.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import runpy


def dot(x,y):
    return sum((a*b for a,b in zip(x,y)),D(0))


def norm(x):
    return dot(x,x).sqrt()


def unit(x):
    n=norm(x)
    return tuple(a/n for a in x)


def phase_dist(x,y):
    return min(norm(tuple(a-b for a,b in zip(x,y))),norm(tuple(a+b for a,b in zip(x,y))))


def multiply_root(coeff,root):
    out=[F(0)]*(len(coeff)+1)
    for j,a in enumerate(coeff):
        out[j]-=a*root
        out[j+1]+=a
    return tuple(out)


def poly(coeff,t):
    y=F(0)
    for a in reversed(coeff):
        y=t*y+a
    return y


def fixed_frame(n,nodes=None):
    """Positive (distinct) Vandermonde nodes give 2n-2 legal directions.
    Returns unnormalized vectors; each physical update is vv.T/(v.Tv).
    """
    if n<2:
        raise ValueError("n>=2 required")
    X=tuple(F(t) for t in (range(1,2*n-1) if nodes is None else nodes))
    if len(X)!=2*n-2 or len(set(X))!=len(X) or min(X)<=0:
        raise ValueError("need 2n-2 distinct positive nodes")
    return tuple(tuple(t**j for j in range(n)) for t in X)


def fixed_frame_certificate(n,nodes=None):
    """Exact positive cosine numerators for all balanced splits.
    Every subset of n rows is Vandermonde-invertible. Balanced splits
    are paired, and only one split in each complementary pair is counted.
    """
    V=fixed_frame(n,nodes)
    nodes=tuple(v[1] for v in V)
    N=tuple(range(len(nodes)))
    count=0
    m=None
    for S in combinations(N,n-1):
        if 0 not in S:
            continue
        P,Q=(F(1),),(F(1),)
        for i,t in enumerate(nodes):
            if i in S:
                P=multiply_root(P,t)
            else:
                Q=multiply_root(Q,t)
        assert all(poly(P,nodes[i])==0 if i in S else poly(Q,nodes[i])==0 for i in N)
        a=sum(b*c for b,c in zip(P,Q))
        assert a>0
        count+=1
        m=a if m is None else min(m,a)
    return count,m


def min_query_count(n,adaptive_slots):
    """Uniform Lipschitz minimax query count; all other directions fixed globally."""
    if n<2 or adaptive_slots<0:
        raise ValueError("n>=2 and slots>=0 required")
    if adaptive_slots==0:
        return 2*n-2
    return n if adaptive_slots>=n-2 else n+1


def _lib():
    return runpy.run_path(str(Path(__file__).with_name("t-tool-2026-resonant-adaptive-magnitudes.py")))


def recover_two_fixed(n,oracle,precision=90):
    """For n>=3, first two directions independent of reads, n reads total.
    Returns (unit x, reads, route): 'plane-anchor', None, or one-based
    index of the first later anchor. For n=2 both reads are fixed.
    """
    if n<2:
        raise ValueError("n>=2 required")
    A=_lib()
    with localcontext() as ctx:
        ctx.prec=precision
        unit=A["unit"]
        basis=A["basis"]
        candidates=A["centres"]
        direction=A["choose_direction"]
        last=A["final_signed_choice"]
        T=A["thresholds"](n)
        count=0
        def read(w):
            nonlocal count
            count+=1
            return max(D(0),D(oracle(tuple(w))))
        k=D(1)/D(2).sqrt()
        u=basis(n,0)
        v=(k,k)+(D(0),)*(n-2)
        a,b=read(u),read(v)
        if n==2:
            # Overwrite impossible noisy values by best unit-trace data line.
            p11=max(D(0),min(D(1),a*a))
            p12=b*b-D(1)/2
            # Largest eigenvector of the 2x2 symmetric estimate; stable when close.
            X=p11-D(1)/2
            R=(X*X+p12*p12).sqrt()
            if not R:
                return u,count,"two-fixed"
            V=(R+X,p12) if X>=0 else (p12,R-X)
            return unit(V),count,"two-fixed"
        cutoff=T[1]*k
        if max(a,b)>=cutoff:
            if a<b:
                a,b=b,a
                u,v=v,u
            eta=cutoff/4
            tail=[]
            for i in range(2,n):
                L=u[:i]+(eta,)+u[i+1:]
                tail.append((norm(L)*read(unit(L))-a)/eta)
            target=1-dot(tail,tail)
            ys=tuple((sign*b-k*a)/k for sign in (-1,1))
            y=min(ys,key=lambda y:abs(a*a+y*y-target))
            u2=tuple((q-k*p)/k for p,q in zip(u[:2],v[:2]))
            x=tuple(a*p+y*q for p,q in zip(u[:2],u2))+tuple(tail)
            return unit(x),count,"plane-anchor"
        rows=[(),(D(1),)]
        data=[a,b/k]
        for j in range(2,n-1):
            H=candidates(rows,data)
            c=direction((tuple(p-q for p,q in zip(x,y)) for x,y in combinations(H,2)),j)
            L=c+(D(1),)+(D(0),)*(n-j-1)
            b=norm(L)*read(unit(L))
            if b>=T[j]:
                eta=T[j]/4
                tail=[]
                for i in range(j+1,n):
                    V=L[:i]+(eta,)+L[i+1:]
                    tail.append((norm(V)*read(unit(V))-b)/eta)
                target=1-dot(tail,tail)
                h=min(H,key=lambda h:abs(dot(h,h)+(b-dot(c,h))**2-target))
                return unit(h+(b-dot(c,h),)+tuple(tail)),count,j+1
            rows.append(c)
            data.append(b)
        X=[h+((1-dot(h,h)).sqrt(),) for h in candidates(rows,data)]
        return last(X,read,n),count,None


def inverse_or_kernel(M):
    """Square Decimal matrix; elementary Gauss-Jordan; no interval guarantee."""
    r=len(M)
    R=[list(row)+[D(int(i==j)) for j in range(r)] for i,row in enumerate(M)]
    piv=[]
    for j in range(r):
        i=len(piv)
        k=max(range(i,r),key=lambda a:abs(R[a][j]))
        if R[k][j]==0:
            continue
        piv.append(j)
        R[i],R[k]=R[k],R[i]
        s=R[i][j]
        R[i]=[x/s for x in R[i]]
        for k in range(r):
            if k==i:
                continue
            t=R[k][j]
            R[k]=[a-t*b for a,b in zip(R[k],R[i])]
    if len(piv)==r:
        return tuple(tuple(row[r:]) for row in R),None
    j=next(i for i in range(r) if i not in piv)
    x=[D(0)]*r
    x[j]=D(1)
    for i,k in enumerate(piv):
        x[k]=-R[i][j]
    return None,unit(x)


def restricted_witness(h,e,N,W,eps):
    """Construct same-prefix, same-reported-suffix pair for full-rank fixed prefix.
    Inputs: compatible orthonormal h,e and normal basis N; W are r unit
    directions on the exact center-p suffix of the controller; r=len(N).
    Returns (p, competitor, mechanism). Required prefix compatibility is
    checked by the caller. The competitor needs eps-noise; p exact.
    """
    eps=D(eps)
    r=len(N)
    if r<1 or len(W)!=r or not 0<eps<=D(1)/16:
        raise ValueError("need r suffix rows and eps in (0,1/16]")
    t=(eps.sqrt()**3).sqrt()
    a=(1-t*t).sqrt()
    p=tuple(a*x+t*y for x,y in zip(h,e))
    q=tuple(a*x-t*y for x,y in zip(h,e))
    M=tuple(tuple(dot(w,z) for z in N) for w in W)
    B,v=inverse_or_kernel(M)
    def lift(c,z):
        n0=(1-dot(z,z)).sqrt()
        return tuple(n0*a+sum((s*u[i] for s,u in zip(z,N)),D(0)) for i,a in enumerate(c))
    if B is not None:
        columns=tuple(zip(*B))
        z0=max(columns,key=norm)
        if norm(z0)<=1/(8*r*eps.sqrt().sqrt()):
            b=tuple(dot(w,q) for w in W)
            d=tuple(dot(w,p)-a for w,a in zip(W,b))
            z=(D(0),)*r
            for _ in range(2*localcontext_prec_guard()):
                s=1-(1-dot(z,z)).sqrt()
                nz=tuple(dot(row,tuple(a+s*b for a,b in zip(d,b))) for row in B)
                if nz==z:
                    break
                z=nz
            return p,lift(q,z),"two-sign centers"
        v=unit(z0)
    s=t/(16*r)
    return p,lift(p,tuple(s*x for x in v)),"near-null center"


def localcontext_prec_guard():
    from decimal import getcontext
    return getcontext().prec
