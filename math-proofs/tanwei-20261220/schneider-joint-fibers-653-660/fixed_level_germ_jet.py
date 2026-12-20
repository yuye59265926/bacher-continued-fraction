"""A176: exact polynomial fixed-level weak-incidence jets.

Coordinates centered at 0; first k variables free, last m solved by
m polynomial equalities with invertible vertical Jacobian. Finite sparse
rational polynomials use exponent tuples. Convexity is not needed for
the sign test (it is needed to interpret #652 mixed MA). Standard library.
Multivariate rational jet and 1D complete sign test implemented; general
real-algebraic arc search from the theorem is NOT implemented.
"""
from fractions import Fraction as Q
from math import prod


def clean(p,n):
    M={}
    for a,c in p.items():
        a=tuple(a)
        if len(a)!=n or any(not isinstance(x,int) or x<0 for x in a):
            raise ValueError("invalid exponent")
        z=Q(c)
        if z:
            M[a]=z
    return M


def total_degree(p):
    return max(map(sum,p),default=0)


def mul(A,B,N):
    C={}
    for u,x in A.items():
        for v,y in B.items():
            w=tuple(a+b for a,b in zip(u,v))
            if sum(w)<=N:
                C[w]=C.get(w,Q(0))+x*y
    return {w:c for w,c in C.items() if c}


def compose(p,coords,npar,N):
    z=(0,)*npar
    powers=[[{z:Q(1)}] for _ in coords]
    ans={}
    for a,c in p.items():
        # All coordinate series in this module are centered at zero.
        if sum(a)>N:
            continue
        w={z:c}
        for j,e in enumerate(a):
            while len(powers[j])<=e:
                powers[j].append(mul(powers[j][-1],coords[j],N))
            w=mul(w,powers[j][e],N)
            if not w:
                break
        for gamma,v in w.items():
            ans[gamma]=ans.get(gamma,Q(0))+v
    return {w:c for w,c in ans.items() if c}


def inverse(H):
    m=len(H)
    A=[list(r)+[Q(i==j) for j in range(m)] for i,r in enumerate(H)]
    for i in range(m):
        j=next((j for j in range(i,m) if A[j][i]),None)
        if j is None:
            raise ValueError("vertical Jacobian not invertible")
        A[i],A[j]=A[j],A[i]
        s=A[i][i]
        A[i]=[a/s for a in A[i]]
        for j in range(m):
            if j!=i and A[j][i]:
                s=A[j][i]
                A[j]=[a-s*b for a,b in zip(A[j],A[i])]
    return tuple(tuple(r[m:]) for r in A)


def input_data(levels,k,gaps):
    if k<1:
        raise ValueError("tool uses at least one free variable")
    m=len(levels)
    n=m+k
    F=tuple(clean(p,n) for p in levels)
    H=tuple(clean(p,n) for p in gaps)
    if any((0,)*n in p for p in F):
        raise ValueError("fixed level does not contain origin")
    J=tuple(tuple(p.get(tuple(int(i==k+j) for i in range(n)),Q(0))
                  for j in range(m)) for p in F)
    R=inverse(J)
    delta=prod(total_degree(p) for p in F)
    return F,H,R,tuple(total_degree(p)*delta for p in H)


def lift(F,R,free,npar,N):
    Y=list(free)+[{} for _ in F]
    k=len(free)
    for d in range(1,N+1):
        rows=[compose(p,Y,npar,d) for p in F]
        support={a for p in rows for a in p if sum(a)==d}
        for a in support:
            x=[p.get(a,Q(0)) for p in rows]
            for j,r in enumerate(R):
                y=-sum(a*b for a,b in zip(r,x))
                if y:
                    Y[k+j][a]=y
    return tuple(Y)


def identity_test(levels,k,gaps,max_order=512):
    F,H,R,B=input_data(levels,k,gaps)
    N=max(B,default=0)
    if N>max_order:
        raise ValueError("exact identity-jet budget exceeded; increase explicitly")
    free=[{tuple(int(j==i) for j in range(k)):Q(1)} for i in range(k)]
    Y=lift(F,R,free,k,N)
    restrictions=tuple(compose(h,Y,k,b) for h,b in zip(H,B))
    return dict(bounds=B,identically_zero=tuple(not p for p in restrictions),
                restrictions=restrictions)


def curve_sides(levels,gaps,max_order=512):
    X=identity_test(levels,1,gaps,max_order=max_order)
    leading=tuple(None if not p else (min(p)[0],p[min(p)]) for p in X["restrictions"])
    signs=tuple(s for s in (1,-1) if all(a is None or a[1]*s**a[0]>0 for a in leading))
    return dict(open_sides=signs,leading=leading,bounds=X["bounds"])


def verify_rational_arc(levels,k,gaps,free_arc,order,max_order=512):
    # free_arc: one list of coefficients (constant first) per free variable.
    if not 1<=order<=max_order or len(free_arc)!=k:
        raise ValueError("invalid arc length or supplied checking order")
    if any(not a or Q(a[0]) for a in free_arc):
        raise ValueError("arc must start at origin")
    F,H,R,B=input_data(levels,k,gaps)
    X=identity_test(levels,k,gaps,max_order=max_order)
    free=tuple({(j,):Q(a[j]) for j in range(1,min(len(a),order+1)) if Q(a[j])}
               for a in free_arc)
    if not any(free):
        raise ValueError("no nonzero free arc jet at available order")
    arc=lift(F,R,free,1,order)
    lead=[]
    for i,h in enumerate(H):
        if X["identically_zero"][i]:
            lead.append(("identity",None))
            continue
        p=compose(h,arc,1,order)
        if not p:
            lead.append(("unknown",None))
            continue
        a=min(p)
        lead.append(("positive" if p[a]>0 else "negative",(a[0],p[a])))
    verdict="witness"
    if any(w=="negative" for w,_ in lead):
        verdict="reject_this_arc"
    elif any(w=="unknown" for w,_ in lead):
        verdict="inconclusive_order"
    return dict(mode=verdict,leading=tuple(lead),normal_jet=arc[k:])


def general_arc_degree_bound(n,D):
    """Basu--Roy Thm 4, then Bezout order for gap degrees at most D."""
    if n<1 or D<2:
        raise ValueError("use ambient n>=1 and D including squared distance")
    A=(2*D+6)*(2*D+5)**(n-1)
    B=5*(n*(2*D+4)+2)*A
    return 4*D**2*A**2*B**2
