"""Exact small planar trimmed W2 fit by a law on at most 1, 2 or 3 sites.

Input rows: (direction_2tuple, [(observed_coordinate, mass), ...]).
Use int, rational str or Fraction. Each observed law has total mass 1.
fit(rows,k,keep) drops all but keep rows and minimizes their W2^2 sum.
Any keep-row subset must span the plane. Uses exact Fraction arithmetic,
but enumerates subsets, weight templates and order cells (small problems).
Returned sites need not be distinct. No assumption of unit directions.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cmp_to_key
from itertools import combinations, product


@dataclass(frozen=True)
class Row:
    a: tuple
    atoms: tuple
    cuts: tuple
    second: F


@dataclass(frozen=True)
class Fit:
    cost: F
    sites: tuple
    weights: tuple
    retained: tuple
    templates: int
    quadratic_subproblems: int


def dot(x,y):
    return sum((a*b for a,b in zip(x,y)), F(0))


def row(a,atoms):
    a=tuple(F(v) for v in a)
    if len(a)!=2 or all(v==0 for v in a):
        raise ValueError("need a nonzero planar row")
    counts={}
    for x,p in atoms:
        x,p=F(x),F(p)
        if p<0:
            raise ValueError("negative mass")
        if p:
            counts[x]=counts.get(x,F(0))+p
    obs=tuple(sorted(counts.items()))
    u=F(0)
    cuts=[u]
    for _,p in obs:
        u+=p
        cuts.append(u)
    if u!=1:
        raise ValueError("total mass must equal 1")
    return Row(a,obs,tuple(cuts),sum(x*x*p for x,p in obs))


def templates(rows,k):
    """Unlabeled extreme weight profiles, removing zero entries; k<=3."""
    P={F(0),F(1)}
    for z in rows:
        for p in z.cuts:
            P.update((p,1-p))
    if k==1:
        return ((F(1),),)
    if k==2:
        xs=((p,1-p) for p in P)
    elif k==3:
        xs=((p,q,1-p-q) for p in P for q in P if p+q<=1)
    else:
        raise ValueError("this implementation supports k=1,2,3")
    return tuple(sorted({tuple(sorted(t for t in x if t>0)) for x in xs}))


def integ(r,lo,hi):
    return sum((x*max(F(0),min(hi,r.cuts[j+1])-max(lo,r.cuts[j]))
                for j,(x,_) in enumerate(r.atoms)), F(0))


def row_cost(r,sites,w):
    L=sorted(zip((dot(r.a,x) for x in sites),w))
    u=F(0)
    s=r.second
    for x,a in L:
        s+=a*x*x-2*x*integ(r,u,u+a)
        u+=a
    return s


def _cross(u,v):
    return u[0]*v[1]-u[1]*v[0]


def _angle_cmp(u,v):
    def half(x):
        return 0 if (x[1]>0 or x[1]==0 and x[0]>=0) else 1
    a,b=half(u),half(v)
    if a!=b:
        return a-b
    s=_cross(u,v)
    return -1 if s>0 else (1 if s<0 else 0)


def _orders(rows,k):
    """List row-order signatures using sectors for pairwise site differences."""
    if k==1:
        return (tuple((0,) for r in rows),)
    B=set()
    for r in rows:
        x,y=r.a
        n=abs(x)+abs(y)
        B.update(((-y/n,x/n),(y/n,-x/n)))
    B=sorted(B,key=cmp_to_key(_angle_cmp))
    E=[]
    for i,v in enumerate(B):
        u=B[(i+1)%len(B)]
        s=(u[0]+v[0],u[1]+v[1])
        assert s!=(0,0)
        E.append(tuple(dot(r.a,s)>0 for r in rows))
    E=tuple(set(E))
    pairs=tuple(combinations(range(k),2))
    out=set()
    for patterns in product(E,repeat=len(pairs)):
        selected=[]
        for j in range(len(rows)):
            ranks=[0]*k
            for (a,b),s in zip(pairs,patterns):
                ranks[b if s[j] else a]+=1
            if len(set(ranks))<k:
                break
            selected.append(tuple(sorted(range(k),key=ranks.__getitem__)))
        if len(selected)==len(rows):
            out.add(tuple(selected))
    return tuple(sorted(out))


def solve_square(A,b):
    n=len(b)
    M=[list(row)+[x] for row,x in zip(A,b)]
    for c in range(n):
        j=next((j for j in range(c,n) if M[j][c]),None)
        if j is None:
            return None
        M[c],M[j]=M[j],M[c]
        p=M[c][c]
        M[c]=[x/p for x in M[c]]
        for j in range(n):
            if j!=c and M[j][c]:
                p=M[j][c]
                M[j]=[x-p*y for x,y in zip(M[j],M[c])]
    return tuple(row[-1] for row in M)


def _model(r,order,w):
    k=len(w)
    f=[F(0)]*(2*k)
    C=[]
    t=F(0)
    for i in order:
        val=integ(r,t,t+w[i])
        f[2*i],f[2*i+1]=r.a[0]*val,r.a[1]*val
        t+=w[i]
    for i,j in zip(order,order[1:]):
        a=[F(0)]*(2*k)
        a[2*i],a[2*i+1]=(-r.a[0],-r.a[1])
        a[2*j],a[2*j+1]=r.a
        C.append(tuple(a))
    return tuple(f),tuple(C)


def _search(rows,w,orders,Binv,incumbent):
    k=len(w)
    cache={}
    best=incumbent
    ans=None
    for order in orders:
        data=[]
        for r,o in zip(rows,order):
            key=(r,o)
            if key not in cache:
                cache[key]=_model(r,o,w)
            data.append(cache[key])
        f=tuple(sum(y) for y in zip(*(x[0] for x in data)))
        z=Binv(f)
        free=sum(r.second for r in rows)-dot(f,z)
        if best is not None and best<=free:
            continue
        C=tuple(dict.fromkeys(a for x in data for a in x[1]))
        g=tuple(dot(a,z) for a in C)
        if all(v>=0 for v in g):
            ans=(free,z)
            best=free
            if best==0:
                return ans
            continue
        J=tuple(Binv(a) for a in C)
        S=tuple(tuple(dot(a,v) for v in J) for a in C)
        for n in range(1,min(len(C),2*k-2)+1):
            for inds in combinations(range(len(C)),n):
                f0=tuple(g[i] for i in inds)
                x=solve_square(tuple(tuple(S[i][j] for j in inds) for i in inds),f0)
                # KKT multiplier is -x for inequalities C x >= 0.
                if x is None or any(v>0 for v in x):
                    continue
                cost=free+dot(x,f0)
                if best is not None and best<=cost:
                    continue
                if any(g[i]-sum(S[i][j]*v for j,v in zip(inds,x))<0
                       for i in range(len(C))):
                    continue
                v=tuple(z[i]-sum(J[j][i]*a for j,a in zip(inds,x))
                        for i in range(2*k))
                ans=(cost,v)
                best=cost
                break
            if ans is not None and best==0:
                return ans
    return ans


def fit(rows,k=2,keep=None):
    rows=tuple(x if isinstance(x,Row) else row(*x) for x in rows)
    m=len(rows)
    if keep is None:
        keep=m
    if not (2<=keep<=m) or k not in (1,2,3):
        raise ValueError("need 2<=keep<=m and k in {1,2,3}")
    W=templates(rows,k)
    best=None
    ans=None
    nqp=0
    for H in combinations(range(m),keep):
        T=[rows[j] for j in H]
        L=sum(z.a[0]**2 for z in T)
        M=sum(z.a[0]*z.a[1] for z in T)
        N=sum(z.a[1]**2 for z in T)
        det=L*N-M*M
        if det<=0:
            raise ValueError("some retained rows do not span the plane")
        O={i:_orders(T,i) for i in range(1,k+1)}
        C=tuple(sorted(W,key=len))
        for w in C:
            def inver(f):
                y=[]
                for i,s in enumerate(w):
                    u,v=f[2*i:2*i+2]
                    y.extend(((N*u-M*v)/(s*det),(-M*u+L*v)/(s*det)))
                return tuple(y)
            nqp+=len(O[len(w)])
            z=_search(T,w,O[len(w)],inver,best)
            if z is not None:
                best,v=z
                ans=(tuple((v[2*i],v[2*i+1]) for i in range(len(w))),w,H)
        # No early exit: validate the span of every admissible retained subset.
    x,w,H=ans
    assert best==sum(row_cost(rows[j],x,w) for j in H)
    return Fit(best,x,w,H,len(W),nqp)


def round_noiseless_four(sites,weights,axes,N):
    """Round the half-grid extreme case of exact matching to the 1/N grid.

    Four distinct rational sites, positive half-grid masses, every given
    projection already has grid masses. Ambient dimension is arbitrary.
    Returns (sites, weights); may move sites off the original given support.
    A noisy fit is not an input for this certificate.
    """
    x=tuple(tuple(F(v) for v in z) for z in sites)
    w=tuple(F(v) for v in weights)
    a=tuple(tuple(F(v) for v in z) for z in axes)
    if int(N)!=N or N<1 or len(x)!=4 or len(set(x))!=4 or len(w)!=4:
        raise ValueError("need positive grid denominator and four distinct sites")
    N=int(N)
    d=len(x[0])
    if not d or any(len(v)!=d for v in x+a) or sum(w)!=1 or min(w)<=0:
        raise ValueError("inconsistent dimension or masses")
    if all((N*v).denominator==1 for v in w):
        return x,w
    if any((2*N*v).denominator!=1 or (2*N*v).numerator%2!=1 for v in w):
        raise ValueError("non-grid case requires all four odd half-grid masses")

    R={}
    for axis in a:
        p=tuple(dot(axis,z) for z in x)
        order=sorted(set(p))
        if len(order)==1:
            continue
        I=tuple(i for i,z in enumerate(p) if z==order[0])
        cut=sum((w[i] for i in I),F(0))
        if len(order)!=2 or len(I)!=2 or (N*cut).denominator!=1:
            raise ValueError("some projection does not have grid masses")
        J=tuple(i for i in range(4) if i not in I)
        R.setdefault(min(I,J),(axis,p,order,cut))
    if not R:
        return (x[0],),(F(1),)
    T=tuple(R.values())
    m=len(T)
    A=tuple(tuple(p[i]-p[0] for i in range(1,4)) for axis,p,_,_ in T)
    basis=None
    for inds in combinations(range(3),m):
        B=tuple(tuple(v[i] for i in inds) for v in A)
        if solve_square(B,(F(0),)*m) is not None:
            basis=(inds,B)
            break
    if basis is None:
        raise ArithmeticError("unreachable: independent two-pair contrasts")
    idx,B=basis
    cuts=sorted({F(0),F(1)}|{cut for _,_,_,cut in T})
    Y=[]
    W=[]
    for lo,hi in zip(cuts,cuts[1:]):
        rhs=tuple(order[0 if lo<cut else 1]-p[0] for _,p,order,cut in T)
        Z=solve_square(B,rhs)
        y=tuple(x[0][j]+sum(t*(x[i+1][j]-x[0][j])
                            for i,t in zip(idx,Z)) for j in range(d))
        Y.append(y)
        W.append(hi-lo)
    return tuple(Y),tuple(W)


if __name__=="__main__":
    R=[((1,0),[(0,"1/3"),(2,"1/3"),(3,"1/3")]),
       ((0,1),[(0,"1/3"),(2,"1/3"),(3,"1/3")]),
       ((1,1),[(0,"1/3"),(4,"1/3"),(6,"1/3")]),
       ((1,-1),[(100,1)])]
    print(fit(R,k=2,keep=3))
