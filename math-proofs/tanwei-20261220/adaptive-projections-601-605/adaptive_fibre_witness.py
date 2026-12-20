"""Exact small-instance witnesses for deterministic adaptive magnitude probes.

Policy: policy(eps: Fraction, history: tuple[Fraction, ...]) -> row or None.
Rows have l1 <= 1; None stops. A row probes |row.x|. The input law is
(dx + d(-x))/2, the returned gap is an observation with noise <= eps.
No numerical dependencies. Sign enumeration and cube vertices are exponential.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, product


def dot(a, b):
    return sum((x*y for x, y in zip(a,b)), F(0))


def norm(x):
    return max(map(abs,x), default=F(0))


def projective_gap(x, y):
    return min(norm(tuple(a-b for a,b in zip(x,y))),
               norm(tuple(a+b for a,b in zip(x,y))))


def affine_solve(rows, rhs, n):
    """One solution and kernel basis, or None. n is needed for empty rows."""
    m = len(rows)
    a = [[F(v) for v in row] + [F(y)] for row,y in zip(rows,rhs)]
    piv = []
    for j in range(n):
        u = next((i for i in range(len(piv), m) if a[i][j]), None)
        if u is None:
            continue
        i = len(piv)
        a[i], a[u] = a[u], a[i]
        t = a[i][j]
        a[i] = [v/t for v in a[i]]
        for h in range(m):
            if h != i and a[h][j]:
                t = a[h][j]
                a[h] = [x-t*y for x,y in zip(a[h],a[i])]
        piv.append(j)
    if any(a[h][-1] for h in range(len(piv),m)):
        return None
    x = [F(0)]*n
    for i,j in enumerate(piv):
        x[j] = a[i][-1]
    ker = []
    for j in range(n):
        if j not in piv:
            v = [F(0)]*n
            v[j] = F(1)
            for i,h in enumerate(piv):
                v[h] = -a[i][j]
            ker.append(tuple(v))
    return tuple(x), tuple(ker)


def tube_extreme(C, c):
    """Return (rho,v) maximizing c.v over Cv=0, ||v||_inf<=1."""
    n = len(c)
    zero = (F(0),)*n
    ker = affine_solve(C, (F(0),)*len(C), n)[1]
    if not any(dot(c,v) for v in ker):
        return F(0),zero
    rank = n-len(ker)
    if not rank:
        v = tuple(F(1 if t >= 0 else -1) for t in c)
        return dot(c,v),v
    best = (F(0),zero)
    for I in combinations(range(n),rank):
        J = [j for j in range(n) if j not in I]
        A = [tuple(a[i] for i in I) for a in C]
        if affine_solve(A,(F(0),)*len(C),rank)[1]:
            continue
        for s in product((-1,1),repeat=len(J)):
            sol = affine_solve(A,[-sum(a[j]*t for j,t in zip(J,s)) for a in C],rank)
            if sol is None or norm(sol[0]) > 1:
                continue
            v = list(zero)
            for i,t in zip(I,sol[0]):
                v[i] = t
            for j,t in zip(J,s):
                v[j] = F(t)
            val = dot(c,v)
            if val > best[0]:
                best = (val,tuple(v))
    assert best[0] > 0
    return best


def largest_strict_bins(d, r):
    """Largest K>=1 with K**r < 2**(d-1); use d>=2, r>=1."""
    if d < 2 or r < 1:
        raise ValueError("need d>=2 and r>=1")
    M = 1 << (d-1)
    lo,hi = 1,M
    while lo+1 < hi:
        k = (lo+hi)//2
        if k**r < M:
            lo = k
        else:
            hi = k
    return lo


@dataclass(frozen=True)
class Witness:
    eps: F
    rows: tuple
    gaps: tuple
    pair: tuple
    rank: int
    # (step, independent rank, survivors, buckets used, effective dependencies)
    trace: tuple


def verify(w, policy=None):
    x,y = w.pair
    if not (norm(x) and norm(y) and projective_gap(x,y) > 0):
        return False
    if len(w.rows) != len(w.gaps):
        return False
    for j,(a,b) in enumerate(zip(w.rows,w.gaps)):
        if (len(a)!=len(x) or sum(map(abs,a))>1 or b<0
            or max(abs(abs(dot(a,x))-b), abs(abs(dot(a,y))-b)) > w.eps):
            return False
        if policy is not None:
            row = policy(w.eps,w.gaps[:j])
            if row is None or tuple(map(F,row)) != a:
                return False
    return True


def witness(policy,d,r,K=None):
    """Return exact common noisy transcript and two distinct symmetric laws.

    If bin proof has eps<=1/2, it certifies quotient >= (1-eps)/eps
    (quotient = half pair separation divided by eps). Otherwise use a
    one-ray common transcript certifying quotient exactly 1.
    """
    if not (d>=2 and 1<=r<=d-1):
        raise ValueError("need d>=2, 1<=r<=d-1")
    if K is None:
        K=largest_strict_bins(d,r)
    if not isinstance(K,int) or not (0<K and K**r < (1 << (d-1))):
        raise ValueError("need positive integer K with K**r < 2**(d-1)")
    rows,gaps,trace = [],[],[]
    if K < 3*r-1:
        eps=F(1)
        pair=((F(1),)+(F(0),)*(d-1),(F(3),)+(F(0),)*(d-1))
        for _ in range(d+r):
            row=policy(eps,tuple(gaps))
            if row is None:
                break
            row=tuple(map(F,row))
            if len(row)!=d or sum(map(abs,row))>1:
                raise ValueError("wrong dimension or row l1>1")
            rows.append(row)
            gaps.append(2*abs(row[0]))
        rank=d-len(affine_solve(rows,(0,)*len(rows),d)[1])
        w=Witness(eps,tuple(rows),tuple(gaps),pair,rank,())
        assert verify(w)
        return w
    tau=F(1,K-r+1)
    eps=r*tau
    A,C = [],[]
    # Distinct sign labels stay distinct by position; z are current coordinates.
    zs=[()]
    for step in range(d+r):
        row=policy(eps,tuple(gaps))
        if row is None:
            break
        row=tuple(map(F,row))
        if len(row)!=d or sum(map(abs,row))>1:
            raise ValueError("wrong dimension or row l1>1")
        k=len(A)
        sol=affine_solve(list(zip(*A)) if A else [()]*d,row,k)
        n_bucket=1
        if sol is None:
            A.append(row)
            C=[c+(F(0),) for c in C]
            zs=[z+(F(t),) for z in zs for t in ((-1,1) if k else (1,))]
            g=F(1)
        else:
            c=sol[0]
            rho,v=tube_extreme(C,c)
            vals=[dot(c,z) for z in zs]
            if not rho:
                assert min(vals)==max(vals)
                g=abs(vals[0])
            else:
                # If the loop has already spent r effective dependencies and
                # sees another, points matching the prefix can be extended
                # exactly along a common null vector if rank stays deficient.
                # Continue rather than relying on a bound in this branch:
                # below we can switch early to such a common exact response.
                if len(C)==r:
                    # With at most d+r total steps and r+1 dependent rows
                    # already certain, terminal rank is at most d-1.
                    z=zs[0]
                    x=affine_solve(A,z,d)[0]
                    g=abs(dot(row,x))
                    rows.append(row); gaps.append(g)
                    trace.append((step+1,k,len(zs),1,len(C)))
                    for _ in range(step+1,d+r):
                        tail=policy(eps,tuple(gaps))
                        if tail is None:
                            break
                        tail=tuple(map(F,tail))
                        if len(tail)!=d or sum(map(abs,tail))>1:
                            raise ValueError("wrong dimension or row l1>1")
                        rows.append(tail); gaps.append(abs(dot(tail,x)))
                    ker=affine_solve(rows,(0,)*len(rows),d)[1]
                    assert ker
                    v=ker[0]
                    T=(2*norm(x)+2)/norm(v)
                    y=tuple(a+T*b for a,b in zip(x,v))
                    w=Witness(eps,tuple(rows),tuple(gaps),(x,y),d-len(ker),tuple(trace))
                    assert verify(w)
                    return w
                left=min(vals)
                width=2*tau*rho
                buckets={}
                for i,val in enumerate(vals):
                    j=min(K-1,int((val-left)//width))
                    assert left+j*width <= val <= left+(j+1)*width
                    buckets.setdefault(j,[]).append(i)
                n_bucket=len(buckets)
                j=max(sorted(buckets),key=lambda j:len(buckets[j]))
                target=left+(F(j)+F(1,2))*width
                zs=[tuple(a+(target-vals[i])/rho*b for a,b in zip(zs[i],v))
                    for i in buckets[j]]
                C.append(c)
                g=abs(target)
        rows.append(row)
        gaps.append(g)
        trace.append((step+1,len(A),len(zs),n_bucket,len(C)))
    x,ker=affine_solve(A,zs[0],d)
    if ker:
        v=ker[0]
        T=(2*norm(x)+2)/norm(v)
        if not norm(x):
            x=tuple(T*a for a in v)
        y=tuple(a+T*b for a,b in zip(x,v))
    else:
        assert len(zs)>=2
        y=affine_solve(A,zs[1],d)[0]
    w=Witness(eps,tuple(rows),tuple(gaps),(x,y),len(A),tuple(trace))
    assert verify(w)
    assert projective_gap(x,y)>=2*(1-eps)
    return w


def one_extra_witness(policy,d):
    """Sharper d+1 budget: quotient >= 2**d-3; no fixed first d directions."""
    if d<2:
        raise ValueError("need d>=2")
    N=1 << (d-1)
    eps=F(1,2*(N-1))
    A,rows,gaps,trace=[],[],[],[]
    zs=[()]
    used=False
    fixed=None
    pair=None
    for step in range(d+1):
        a=policy(eps,tuple(gaps))
        if a is None:
            break
        a=tuple(map(F,a))
        if len(a)!=d or sum(map(abs,a))>1:
            raise ValueError("wrong dimension or row l1>1")
        k=len(A)
        dep=affine_solve(list(zip(*A)) if A else [()]*d,a,k)
        if fixed is not None:
            g=abs(dot(a,fixed))
        elif dep is None:
            A.append(a)
            zs=[z+(F(t),) for z in zs for t in ((-1,1) if k else (1,))]
            g=F(1)
        elif used:
            # Two rank stalls force the final full row matrix rank below d.
            fixed=affine_solve(A,zs[0],d)[0]
            g=abs(dot(a,fixed))
        elif k<d:
            # No future dependence if final rank reaches d. Adopt one
            # prior sign pattern but retain both signs of each new row.
            used=True
            zs=zs[:1]
            g=abs(dot(dep[0],zs[0]))
        else:
            assert step==d and len(zs)==N
            c=dep[0]
            val=sorted((abs(dot(c,z)),z) for z in zs)
            i=min(range(N-1), key=lambda i:val[i+1][0]-val[i][0])
            target=(val[i][0]+val[i+1][0])/2
            rho,v=tube_extreme((),c)
            out=[]
            for _,z in val[i:i+2]:
                old=dot(c,z)
                side=1 if old>=0 else -1
                delta=(side*target-old)/rho if rho else F(0)
                assert abs(delta)<=eps
                q=tuple(x+delta*y for x,y in zip(z,v))
                out.append(affine_solve(A,q,d)[0])
            pair=tuple(out)
            g=target
        rows.append(a); gaps.append(g)
        trace.append((step+1,k+(len(A)>k),len(zs),1,int(used)))
    if pair is None:
        x=affine_solve(A,zs[0],d)[0] if fixed is None else fixed
        ker=affine_solve(rows,(F(0),)*len(rows),d)[1]
        if ker:
            v=ker[0]
            T=(2*norm(x)+2)/norm(v)
            if not norm(x):
                x=tuple(T*a for a in v)
            pair=(x,tuple(a+T*b for a,b in zip(x,v)))
        else:
            pair=(x,affine_solve(A,zs[1],d)[0])
    rank=d-len(affine_solve(rows,(F(0),)*len(rows),d)[1])
    w=Witness(eps,tuple(rows),tuple(gaps),pair,rank,tuple(trace))
    assert verify(w)
    assert projective_gap(*pair)>=2*(1-eps)
    return w
