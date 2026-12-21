"""A432: weighted CAT(0) axis plans and rational block-center certificates.

Inputs are radii (not squared) and squared-distance tables. No graph
embedding search. No full CAT(0) recognition is asserted: the midpoint
chain obstruction is necessary; the product/Hilbert plan is sufficient.
"""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt


def _table(A,n):
    if len(A)!=n or any(len(row)!=n for row in A):
        raise ValueError("square table of the stated size required")
    Q=[list(map(F,row)) for row in A]
    if any(Q[i][i] for i in range(n)) or any(
        Q[i][j]!=Q[j][i] or Q[i][j]<0 for i,j in combinations(range(n),2)):
        raise ValueError("hollow nonnegative symmetric table required")
    return Q


def axis_plan(radii,squared):
    """Return rational interval layers (weight, graph of forbidden pairs).

    Coordinate length in a layer is radius*sqrt(weight). All cube factors
    share the label names but have their own graph. A rejected radial
    condition does not certify non-CAT(0).
    """
    r=list(map(F,radii));n=len(r)
    if not n or min(r)<0:
        raise ValueError("nonempty nonnegative radial list required")
    A=_table(squared,n)
    t={F(0),F(1)}
    edge={}
    for i,j in combinations(range(n),2):
        s=A[i][j]-r[i]**2-r[j]**2
        if not 0<=s<=2*r[i]*r[j]:
            raise ValueError("table outside weighted axis interval")
        g=s/(2*r[i]*r[j]) if r[i]*r[j] else F(0)
        edge[i,j]=g
        t.add(g)
    cut=sorted(t)
    return [(b-a,tuple(e for e,g in edge.items() if g>=b))
            for a,b in zip(cut,cut[1:])]


def replay_axis(radii,plan):
    """Reconstruct squared table from an axis plan by pair path-length laws."""
    r=list(map(F,radii));n=len(r)
    if not n or min(r)<0:
        raise ValueError("nonempty nonnegative radial list required")
    W=[(F(w),set(edges)) for w,edges in plan]
    pairs=set(combinations(range(n),2))
    if sum(w for w,_ in W)!=1 or any(w<=0 or not e<=pairs for w,e in W):
        raise ValueError("invalid layer plan")
    D=[[F(0)]*n for _ in r]
    for i,j in pairs:
        a,b=r[i],r[j]
        D[i][j]=D[j][i]=sum(w*((a+b)**2 if (i,j) in e else a*a+b*b) for w,e in W)
    return D


def residual_box(radii,cross_squared):
    """Sufficient construction BOX on CENTER SQUARED distances (not necessary)."""
    r=list(map(F,radii));n=len(r)
    if not n or min(r)<0:
        raise ValueError("nonempty nonnegative radial list required")
    C=_table(cross_squared,n)
    lo,hi=[[F(0)]*n for _ in r],[[F(0)]*n for _ in r]
    for i,j in combinations(range(n),2):
        lo[i][j]=lo[j][i]=max(F(0),C[i][j]-(r[i]+r[j])**2)
        hi[i][j]=hi[j][i]=C[i][j]-r[i]**2-r[j]**2
    return lo,hi


def sqrt_box(x,bits=55):
    x=F(x)
    if x<0 or bits<1:
        raise ValueError("positive precision and nonnegative rational square")
    p=x.numerator<<(2*bits)
    u=isqrt(p//x.denominator)
    a=F(u,1<<bits)
    return (a,a) if u*u*x.denominator==p else (a,F(u+1,1<<bits))


def midpoint_chain(radii,cross_squared,bits=55):
    """Find a necessary obstruction to actual CAT(0) multipopulation data.

    Returns a negative-pair or strict path witness; None only means no
    such witness at this precision. NOT testing the sufficient model box.
    """
    r=list(map(F,radii));n=len(r)
    C=_table(cross_squared,n)
    _,U2=residual_box(r,C)
    U=[[F(0)]*n for _ in r]
    paths=[[[] for _ in r] for _ in r]
    for i in range(n):
        paths[i][i]=[i]
        for j in range(i+1,n):
            if U2[i][j]<0:
                return {"kind":"negative-pair-square","pair":(i,j),"square":U2[i][j]}
            U[i][j]=U[j][i]=sqrt_box(U2[i][j],bits)[1]
            paths[i][j]=[i,j]; paths[j][i]=[j,i]
    for k in range(n):
        for i in range(n):
            for j in range(n):
                b=U[i][k]+U[k][j]
                if b<U[i][j]:
                    U[i][j]=b
                    paths[i][j]=paths[i][k][:-1]+paths[k][j]
    for i,j in combinations(range(n),2):
        a=max(F(0),sqrt_box(C[i][j],bits)[0]-r[i]-r[j])
        if a>U[i][j]:
            return {"kind":"strict-chain","pair":(i,j),"path":paths[i][j],
                    "path_upper":U[i][j],"pair_lower":a}
    return None


def saturation_decision(radii,cross_squared):
    """'yes' or 'no' if resolved by saturated connectivity; else 'unknown'."""
    r=list(map(F,radii));n=len(r)
    lo,hi=residual_box(r,cross_squared)
    if any(hi[i][j]<0 for i,j in combinations(range(n),2)):
        return "no"
    todo=[0];seen={0}
    for i in todo:
        for j in range(n):
            if j not in seen and hi[i][j]==0:
                todo.append(j);seen.add(j)
    if len(seen)!=n:
        return "unknown"
    return "yes" if all(lo[i][j]==0 for i,j in combinations(range(n),2)) else "no"


def gram_psd(squared):
    """Exact PSD test for anchored Gram, including singular/coincident centers."""
    n=len(squared)
    Q=_table(squared,n)
    G=[[(Q[i][0]+Q[j][0]-Q[i][j])/2 for j in range(1,n)] for i in range(1,n)]
    while G:
        if any(G[i][i]<0 for i in range(len(G))):
            return False
        i=next((i for i in range(len(G)) if G[i][i]>0),None)
        if i is None:
            return all(a==0 for row in G for a in row)
        E=[j for j in range(len(G)) if j!=i]
        G=[[G[a][b]-G[a][i]*G[i][b]/G[i][i] for b in E] for a in E]
    return True


def residual_hilbert(radii,cross_squared,center_squared):
    """Verify a proposed constructive Hilbert-center solution, or return False."""
    n=len(radii)
    L=_table(center_squared,n)
    lo,hi=residual_box(radii,cross_squared)
    return all(lo[i][j]<=L[i][j]<=hi[i][j] for i,j in combinations(range(n),2)) and gram_psd(L)


def residual_dual_lower(radii,cross_squared,stress_vectors):
    """Strictly positive result certifies no Hilbert residual center solution.

    Not a criterion against CAT(0) realization in a different model.
    Stress is represented by a rational sum of zero-sum rank-one vectors.
    For a void BOX use the pairwise box test rather than this function.
    """
    n=len(radii)
    lo,hi=residual_box(radii,cross_squared)
    Z=[list(map(F,z)) for z in stress_vectors]
    if not Z or any(len(z)!=n or sum(z)!=0 for z in Z):
        raise ValueError("expected nonempty zero-sum stress factors")
    ans=F(0)
    for i,j in combinations(range(n),2):
        if hi[i][j]<lo[i][j]:
            raise ValueError("void product-model box")
        s=sum(z[i]*z[j] for z in Z)
        ans+=2*s*(lo[i][j] if s>=0 else hi[i][j])
    return ans



def axis_radius_dual_lower(squared,lower_weights,upper_weights,bits=55):
    """Strictly positive certifies NO real radii for the axis model (1).

    Multipliers are dictionaries on sorted distinct-label pairs. The
    result is a rigorous lower enclosure; None denotes unbounded dual
    infimum on a coordinate. No claim is made about other CAT(0) models.
    """
    n=len(squared)
    if n<2:
        raise ValueError("at least two labels required")
    D=_table(squared,n)
    E=set(combinations(range(n),2))
    a={e:F(v) for e,v in lower_weights.items()}
    b={e:F(v) for e,v in upper_weights.items()}
    if not (set(a)|set(b))<=E or any(x<0 for x in tuple(a.values())+tuple(b.values())):
        raise ValueError("nonnegative multipliers on canonical label pairs")
    la,mu=[F(0)]*n,[F(0)]*n
    v=F(0)
    for (i,j),w in a.items():
        la[i]+=w
        la[j]+=w
        v+=w*sqrt_box(D[i][j],bits)[0]
    for (i,j),w in b.items():
        mu[i]+=w
        mu[j]+=w
        v-=w*D[i][j]
    for x,y in zip(la,mu):
        if not y:
            if x:
                return None
        else:
            v-=x*x/(4*y)
    return v
