"""A305: single-matroid basis covariance certificates and tree ladder controls.
Standard library, exact rational arithmetic. Listing bases is for small checks.
"""
from fractions import Fraction as F
from itertools import combinations
from math import prod


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def family(m,bases,validate=True):
    if m<1:
        raise ValueError("nonempty ground set required")
    S=tuple(sorted({frozenset(B) for B in bases},key=lambda B:tuple(sorted(B))))
    if not S:
        raise ValueError("nonempty base family required")
    r=len(S[0])
    if any(len(B)!=r or not B.issubset(range(m)) for B in S):
        raise ValueError("not equal-size sets on the declared ground set")
    if validate:
        D=set(S)
        for B,C in ((B,C) for B in S for C in S):
            for i in B-C:
                if not any(((B-{i})|{j}) in D for j in C-B):
                    raise ValueError("not the bases of a matroid")
    return S,r


def fundamental_components(m,S):
    S=set(S)
    B=next(iter(S))
    e=[[] for _ in range(m)]
    for i in B:
        B1=B-{i}
        for j in range(m):
            if j not in B and (B1|{j}) in S:
                e[i].append(j);e[j].append(i)
    seen=set(); out=[]
    for i in range(m):
        if i not in seen:
            seen.add(i); V=[i]
            for v in V:
                for w in e[v]:
                    if w not in seen:
                        seen.add(w); V.append(w)
            out.append(tuple(sorted(V)))
    return tuple(out)


def _var(weight,values):
    W=sum(weight); mean=dot(weight,values)/W
    return sum(a*(b-mean)**2 for a,b in zip(weight,values))/W


def basis_certificate(weights,bases,score,validate=True,base_masses=None):
    """Actual variance, up/down expected fiber variance, component bound.
    Optional base_masses supplies an arbitrary positive law on exactly the bases;
    then use its largest exchange-neighbor ratio instead of product weights.
    """
    w=tuple(map(F,weights));a=tuple(map(F,score));m=len(w)
    if min(w)<=0 or len(a)!=m:
        raise ValueError("positive weights and full probe required")
    S,r=family(m,bases,validate)
    comp=fundamental_components(m,S)
    if base_masses is None:
        mass={B:prod(w[i] for i in B) for B in S}
        localR=None
    else:
        mass={frozenset(B):F(v) for B,v in base_masses.items()}
        if set(mass)!=set(S) or min(mass.values())<=0:
            raise ValueError("supply a positive mass for every base")
        localR=max((max(mass[B]/mass[C],mass[C]/mass[B])
                    for B,C in combinations(S,2) if len(B^C)==2),default=F(1))
    val={B:sum(a[i] for i in B) for B in S}
    Z=sum(mass.values())
    def fibers(up):
        out={}
        for B in S:
            for e in (set(range(m))-B if up else B):
                A=B|{e} if up else B-{e}
                out.setdefault(A,[]).append(B)
        norm=(m-r if up else r)*Z
        if not norm:
            return F(0)
        return sum(sum(mass[B] for B in seq)*
                   _var([mass[B] for B in seq],[val[B] for B in seq])
                   for seq in out.values())/norm
    component_floor=F(0); const=[]; Bs=S[0]
    for C in comp:
        s=len(C)
        if s<2:
            continue
        k=sum(i in Bs for i in C)
        if localR is None:
            R=max(w[i] for i in C)/min(w[i] for i in C)
            denominator=min(k,s-k)
        else:
            R=localR
            denominator=min(r,m-r)
        cf=1/(2*R*s*(s-1)*denominator)
        mn=sum(a[i] for i in C)/s
        component_floor+=cf*sum((a[i]-mn)**2 for i in C)
        const.append((C,cf))
    return {"variance":_var(list(mass.values()),list(val.values())),
            "up":fibers(True),"down":fibers(False),"components":comp,
            "component_curvature_floor":tuple(const),
            "directional_floor":component_floor}


def ladder(n,circular=False):
    if n< (3 if circular else 2):
        raise ValueError("ladder too small")
    a=tuple((i,(i+1)%n) for i in range(n if circular else n-1))
    return a+tuple((n+i,n+j) for i,j in a)+tuple((i,n+i) for i in range(n))


def _inverse(A):
    n=len(A)
    T=[[F(x) for x in row]+[F(i==j) for j in range(n)]
       for i,row in enumerate(A)]
    for j in range(n):
        p=next((i for i in range(j,n) if T[i][j]),None)
        if p is None:
            raise ValueError("need connected (grounded matrix nonsingular)")
        T[j],T[p]=T[p],T[j]
        c=T[j][j]
        T[j]=[x/c for x in T[j]]
        for i in range(n):
            if i!=j and T[i][j]:
                c=T[i][j]
                T[i]=[x-c*y for x,y in zip(T[i],T[j])]
    return [row[n:] for row in T]


def tree_currents(n,edges,weights=None):
    """Return rational current kernel J_e,f = b_e^T L^+ b_f.
    Projection kernel is sqrt(w_e w_f)*J; covariance stays rational.
    Connected loopless multigraphs allowed; listed edges have distinct IDs.
    """
    E=tuple(edges);m=len(E)
    w=(F(1),)*m if weights is None else tuple(map(F,weights))
    if n<2 or len(w)!=m or not w or min(w)<=0:
        raise ValueError("bad graph size or positive weights")
    L=[[F(0)]*n for _ in range(n)]
    for (i,j),a in zip(E,w):
        if not 0<=i<n or not 0<=j<n or i==j:
            raise ValueError("bad edge")
        L[i][i]+=a;L[j][j]+=a;L[i][j]-=a;L[j][i]-=a
    G=_inverse([row[:-1] for row in L[:-1]])
    G=[row+[F(0)] for row in G]+[[F(0)]*n]
    return tuple(tuple(G[i][k]-G[i][l]-G[j][k]+G[j][l] for k,l in E)
                 for i,j in E)


def tree_covariance(n,edges,weights=None):
    E=tuple(edges);m=len(E)
    w=(F(1),)*m if weights is None else tuple(map(F,weights))
    J=tree_currents(n,E,w)
    p=tuple(w[i]*J[i][i] for i in range(m))
    C=tuple(tuple(p[i]*(1-p[i]) if i==j else -w[i]*w[j]*J[i][j]**2
                  for j in range(m)) for i in range(m))
    return p,C
