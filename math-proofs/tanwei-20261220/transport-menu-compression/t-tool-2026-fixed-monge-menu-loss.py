"""A263: sharp cost of replacing a fixed Monge target menu by its extremes.

Shows the maximum LOSS over arbitrary pairs of source probability vectors.
Input matrix uses physical row and column order; entries int/Fraction/rational
str. Only the columns in the allowed menu have to be Monge together.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from math import lcm


def _rows(cost, allowed):
    c=tuple(tuple(map(F,row)) for row in cost)
    if not c or not c[0] or any(len(r)!=len(c[0]) for r in c):
        raise ValueError("nonempty rectangular cost matrix required")
    m,n=len(c),len(c[0])
    ys=tuple(range(n)) if allowed is None else tuple(sorted(set(allowed)))
    if not ys or any(not isinstance(y,int) or not 0<=y<n for y in ys):
        raise ValueError("invalid target menu")
    L=ys[0]
    z=tuple(tuple((c[0][y]-c[0][L])-(c[i][y]-c[i][L])
                   for i in range(m)) for y in ys)
    for j in range(1,len(z)):
        if any(z[j][i+1]-z[j][i] < z[j-1][i+1]-z[j-1][i] for i in range(m-1)):
            raise ValueError("not Monge on the stated target menu")
    return c,ys,z


def fixed_menu_zero(cost,allowed=None):
    """Exact yes/no for zero worst source loss on this fixed menu."""
    c,ys,z=_rows(cost,allowed)
    p=z[-1]
    for q in z[1:-1]:
        previous=None
        for i in range(len(p)-1):
            a=p[i+1]-p[i]
            if a:
                b=q[i+1]-q[i]
                if previous is not None:
                    aa,bb=previous
                    if bb*a>b*aa:
                        return False
                previous=a,b
    return True


@dataclass(frozen=True)
class Loss:
    gap: F
    alpha: object = None
    beta: object = None
    allowed: tuple = ()
    internal_target: object = None
    source_intervals: object = None
    endpoint_value: object = None
    interval_value: object = None


def _scan_at(p,q,t):
    # Ordered intervals [a,b] and [c,d], with b<=c.
    m=len(p)
    best=None
    left=None
    for c in range(1,m-1):
        for a in range(c):
            width=p[c]-p[a]
            if width:
                score=(q[c]-q[a]-t)/width
                if best is None or score>best:
                    best,left=score,(a,c)
        if left is None:
            continue
        for d in range(c+1,m):
            width=p[d]-p[c]
            if width and best > (q[d]-q[c]+t)/width:
                return (*left,c,d)
    return None


def exact_worst_loss(cost,allowed=None):
    """Exact largest gap and a two-cell witness; no optimization over α,β needed.

    For rational C uses separation plus rational-denominator spacing, not a
    floating point near-optimality criterion.
    """
    c,ys,z=_rows(cost,allowed)
    if len(ys)<=2 or len(c)<=2 or z[-1][-1]==0:
        return Loss(F(0),allowed=ys)
    den=1
    for q in z:
        for v in q:
            den=lcm(den,v.denominator)
    zz=tuple(tuple(int(den*v) for v in q) for q in z)
    p=zz[-1]
    S=p[-1]
    def threshold(t):
        for j in range(1,len(ys)-1):
            q=zz[j]
            ib=_scan_at(p,q,t)
            if ib is not None:
                a,b,c0,d=ib
                u,v=p[b]-p[a],p[d]-p[c0]
                value=F(v*(q[b]-q[a])-u*(q[d]-q[c0]),u+v)
                assert value>t
                return value,j,ib
        return None
    best=threshold(F(0))
    if best is None:
        return Loss(F(0),allowed=ys)
    hi=F(S,4)
    spacing=F(1,S*S)
    while hi-best[0]>=spacing:
        mid=(hi+best[0])/2
        got=threshold(mid)
        if got is None:
            hi=mid
        else:
            best=got
    val,j,(a,b,c0,d)=best
    aa=[F(0)]*len(c)
    bb=aa.copy()
    u,v=p[b]-p[a],p[d]-p[c0]
    w=F(v,u+v)
    aa[a]+=w
    aa[d]+=1-w
    bb[b]+=w
    bb[c0]+=1-w
    L=ys[0]
    base=w*(c[a][L]-c[b][L])+(1-w)*(c[d][L]-c[c0][L])
    gap=val/den
    return Loss(gap,tuple(aa),tuple(bb),ys,ys[j],((a,b),(c0,d)),base,base+gap)


def _mass(seq,m):
    w=tuple(map(F,seq))
    if len(w)!=m or any(x<0 for x in w) or sum(w)!=1:
        raise ValueError("invalid source probability vector")
    return w


def _cells(a,b):
    i=j=0
    u,v=a[0],b[0]
    while i<len(a) and j<len(b):
        w=min(u,v)
        if w:
            yield i,j,w
        u,v=u-w,v-w
        if not u:
            i+=1
            if i<len(a):
                u=a[i]
        if not v:
            j+=1
            if j<len(b):
                v=b[j]


def conditioned_loss_bound(cost,alpha,beta,allowed=None):
    """Instance-dependent bound and endpoint optimal value via ordered matching.

    It may overestimate the actual loss because each pair may attain its
    bound at a different internal target column.
    """
    c,ys,z=_rows(cost,allowed)
    m=len(c)
    alpha,beta=_mass(alpha,m),_mass(beta,m)
    p=z[-1]
    stack=[]
    base=F(0)
    bound=F(0)
    for a,b,w in _cells(alpha,beta):
        base+=w*(c[a][ys[0]]-c[b][ys[0]])
        A=abs(p[a]-p[b])
        if not A:
            continue
        supply=w*A
        if a<b:
            stack.append((a,b,supply,A))
        else:
            while supply and stack:
                r,s,have,U=stack.pop()
                match=min(supply,have)
                margin=max((q[s]-q[r])/U-(q[a]-q[b])/A for q in z)
                bound+=match*margin
                supply-=match
                if match<have:
                    stack.append((r,s,have-match,U))
    endpoint_value=base+sum((d for a,b,d,A in stack),F(0))
    return bound,endpoint_value


def noise_interval(estimated_gap,epsilon):
    """If each cost changes by <=epsilon, even to a non-Monge table."""
    g,e=F(estimated_gap),F(epsilon)
    if min(g,e)<0:
        raise ValueError("nonnegative gap and error required")
    return max(F(0),g-4*e),g+4*e
