"""A121: certificates for generic weighted finite-projection identification.

Standard library only. Graph fibres and nullspace operations use exact
rationals. Bounds from failure_interval() and grid_bits() are rigorous;
the fast scan in recommend() only flags candidate budgets for exact check.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import exp, log, log2


def _ln_series(x, terms):
    t=F(x-1,x+1)
    v=t
    out=F(0)
    for j in range(terms):
        out+=2*v/(2*j+1)
        v*=t*t
    tail=2*v/((2*terms+1)*(1-t*t))
    return out,out+tail


def log_bounds(n,terms=28):
    """Rational lower/upper bounds for ln(n), integer n>=1."""
    if n<1 or terms<1:
        raise ValueError("positive integer argument and term count required")
    e=n.bit_length()-1
    a,b=_ln_series(F(n,2**e),terms)
    c,d=_ln_series(F(2),terms)
    return a+e*c,b+e*d


def _down(x,S):
    return F((x.numerator*S)//x.denominator,S)


def _up(x,S):
    return -_down(-x,S)


def failure_interval(B,blocks,bits=84):
    """Certified interval for the union-bound sum for d blocks, B vertices."""
    m=sum(blocks)
    if (B<3 or len(blocks)<2 or any(t<1 or t>(m+1)//2 for t in blocks)
        or bits<2):
        raise ValueError("B>=3; >=2 positive blocks, each <=ceil(m/2)")
    L,H=log_bounds(B,max(16,(bits+15)//3))
    l2,h2=log_bounds(2,max(16,(bits+15)//3))
    scale=2**bits
    low,high=_down(L/h2,scale),_up(H/l2,scale)
    P,Q=[low],[high]
    for j in range(max(blocks)):
        c=F(m,4*(m-j))
        u,v=1-c/L,1-c/H
        assert 0<u<=v<1
        low,high=_down(low*u,scale),_up(high*v,scale)
        P.append(low)
        Q.append(high)
    return sum(P[t] for t in blocks),sum(Q[t] for t in blocks)


def balanced(d,m):
    if d<2 or m<d:
        raise ValueError("m>=d>=2 required")
    t,r=divmod(m,d)
    return (t+1,)*r+(t,)*(d-r)


def one_sided_vertices(q,m):
    return (m+1)*(q-1)+2


def recommend(d,q,mmax=50000,other=None,bits=84):
    """Return a certified sufficient count.

    other=None is q atoms versus an arbitrary law. Otherwise the two
    support caps are q and other. We also keep the older linear fallback.
    This is not an optimal direction count or a check of a specific list.
    """
    if d<2 or q<1 or (other is not None and other<1):
        raise ValueError("d>=2 and positive caps required")
    k=q if other is None else min(q,other)
    fallback=(d-1)*k+1
    for m in range(d,min(fallback,mmax+1)):
        B=one_sided_vertices(q,m) if other is None else q+other
        if B<=3:
            return dict(m=m,vertices=B,method="singleton-free, <=3 words")
        blocks=balanced(d,m)
        L=log(B)
        x=log2(B)
        P=[x]
        for j in range(max(blocks)):
            x *= 1-m/(4*(m-j)*L)
            P.append(x)
        if sum(P[t] for t in blocks)>1.000001:
            continue
        low,high=failure_interval(B,blocks,bits)
        if high<1:
            return dict(m=m,vertices=B,blocks=blocks,interval=(low,high),
                        method="cycle contraction")
    return dict(m=fallback,method="general-position linear bound")


def grid_bits(d,m,B,risk_bits=10):
    """Safe independent uniform grid exponent; success >=1-2^-risk_bits.

    Assumes the chosen number of colours guarantees a pinning pattern for
    each singleton-free b<=B family (and m>=d). The grid is 0..2**L-1.
    """
    if d<2 or m<d or B<2 or risk_bits<1:
        raise ValueError("invalid grid parameters")
    s=d*(B-1)
    large=(B*s).bit_length()+s*(m*B*B).bit_length()
    return risk_bits+1+max(large,d.bit_length())


def dot(u,v):
    return sum(a*b for a,b in zip(u,v))


def fibre_cycles(words,directions):
    """Build one 2-regular coloured multigraph; reject singleton fibres."""
    words=tuple(tuple(map(F,v)) for v in words)
    ds=tuple(tuple(map(F,v)) for v in directions)
    if len(words)<2 or len(words)!=len(set(words)) or len(set(map(len,words+ds)))!=1:
        raise ValueError("distinct equal-length words/directions required")
    out=[]
    for h,a in enumerate(ds):
        fibres=defaultdict(list)
        for i,x in enumerate(words):
            fibres[dot(a,x)].append(i)
        for cell,group in fibres.items():
            if len(group)==1:
                raise ValueError("singleton fibre in direction %d at %s" % (h,cell))
            # Two opposite copies in a 2-vertex cell are intentional.
            out.extend((group[i],group[(i+1)%len(group)],h)
                       for i in range(len(group)))
    return tuple(out)


def _rref(B,n):
    A=[list(map(F,r)) for r in B]
    piv=[]
    for j in range(n):
        h=len(piv)
        t=next((i for i in range(h,len(A)) if A[i][j]),None)
        if t is None:
            continue
        A[h],A[t]=A[t],A[h]
        x=A[h][j]
        A[h]=[z/x for z in A[h]]
        for i,r in enumerate(A):
            if i!=h and r[j]:
                c=r[j]
                A[i]=[a-c*b for a,b in zip(r,A[h])]
        piv.append(j)
        if len(piv)==len(A):
            break
    return A,tuple(piv)


def joint_compress(p,q,directions):
    """Compress a distinct finite competitor p while preserving all projections.

    q is the fixed reference probability table. The input p is assumed to
    have equal projections. Return a different law on <=sum_j r_j-m+1
    atoms, with no denominator assumption. This is a small exact routine.
    """
    p={tuple(map(F,v)):F(w) for v,w in p.items() if w}
    q={tuple(map(F,v)):F(w) for v,w in q.items() if w}
    ds=tuple(tuple(map(F,v)) for v in directions)
    if (not p or not q or not ds or min(p.values())<=0 or min(q.values())<=0
        or sum(p.values())!=1 or sum(q.values())!=1 or p==q
        or len(set(map(len,tuple(p)+tuple(q)+ds)))!=1):
        raise ValueError("distinct normalized laws and compatible maps required")
    P=tuple(p)
    z=list(p.values())
    stuck=next(i for i,v in enumerate(P) if p[v]>q.get(v,0))
    rows=[]
    sizes=[]
    for a in ds:
        pm,qm=defaultdict(F),defaultdict(F)
        idx=defaultdict(list)
        for i,v in enumerate(P):
            key=dot(a,v)
            pm[key]+=p[v]
            idx[key].append(i)
        for v,w in q.items():
            qm[dot(a,v)]+=w
        if pm!=qm:
            raise ValueError("projected masses do not match")
        sizes.append(len(pm))
        for ii in idx.values():
            at=set(ii)
            rows.append(tuple(int(i in at) for i in range(len(P))))
    while True:
        active=[i for i,v in enumerate(z) if v]
        rr,piv=_rref([[r[i] for i in active] for r in rows],len(active))
        free=next((j for j in range(len(active)) if j not in piv),None)
        if free is None:
            break
        ker=[F(0)]*len(active)
        ker[free]=F(1)
        for i,j in enumerate(piv):
            ker[j]=-rr[i][free]
        assert stuck in active
        if ker[active.index(stuck)]<0:
            ker=[-v for v in ker]
        alpha=min(z[i]/(-c) for i,c in zip(active,ker) if c<0)
        for i,c in zip(active,ker):
            z[i]+=alpha*c
    out={v:w for v,w in zip(P,z) if w}
    assert sum(out.values())==1 and min(out.values())>0
    assert out[P[stuck]]>=p[P[stuck]]>q.get(P[stuck],0)
    assert len(out)<=sum(sizes)-len(ds)+1
    return out


def _det(rows):
    X=[list(map(F,r)) for r in rows]
    ans=F(1)
    for j in range(len(X)):
        nz=next((i for i in range(j,len(X)) if X[i][j]),None)
        if nz is None:
            return F(0)
        if nz!=j:
            X[nz],X[j]=X[j],X[nz]
            ans=-ans
        val=X[j][j]
        ans*=val
        for i in range(j+1,len(X)):
            c=X[i][j]/val
            if c:
                X[i]=[a-c*b for a,b in zip(X[i],X[j])]
    return ans


def pinning_determinants(vertices,trees,directions):
    """Validate trees and return actual/witness determinants exactly."""
    V=tuple(vertices)
    d=len(trees)
    ds=tuple(tuple(map(F,u)) for u in directions)
    if len(V)<2 or len(V)!=len(set(V)) or not ds or any(len(s)!=d for s in ds):
        raise ValueError("incompatible vertices, trees or directions")
    root=V[0]
    J={v:i for i,v in enumerate(V[1:])}
    owner={}
    for a,T in enumerate(trees):
        if len(T)!=len(V)-1:
            raise ValueError("each tree must span with |V|-1 edges")
        reach={root}
        for u,v,h in T:
            if u not in V or v not in V or u==v or not 0<=h<len(ds):
                raise ValueError("invalid tree edge")
            if owner.setdefault(h,a)!=a:
                raise ValueError("a colour is shared between trees")
        while True:
            new=reach|{u for u,v,h in T if v in reach}|{v for u,v,h in T if u in reach}
            if new==reach:
                break
            reach=new
        if len(reach)!=len(V):
            raise ValueError("tree is not connected")
    def rows(D):
        out=[]
        for T in trees:
            for u,v,h in T:
                r=[F(0)]*(d*(len(V)-1))
                for node,sign in ((u,1),(v,-1)):
                    if node!=root:
                        for j,x in enumerate(D[h]):
                            r[d*J[node]+j]=sign*x
                out.append(r)
        return out
    sample=[tuple(int(owner.get(h,-1)==i) for i in range(d)) for h in range(len(ds))]
    orig,witness=_det(rows(ds)),_det(rows(sample))
    assert abs(witness)==1
    return orig,witness
