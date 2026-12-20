"""Exact planar paired rank-band certificate and W1 two-envelope fit.

paired_rows(points,axes) gives bands between each two consecutive projected
positions. hard_cover(rows) seeks k freely placed sites with all ranks in
their bands. soft_cover(rows) minimizes the sum (not normalized) of
rank-band distances, by exact rational arrangement vertices and profile DP.
For k equal-weight sites, cost to both empirical band-endpoint readouts is
baseline + 2*soft_cost/k. Requires two nonparallel axes. Small fixed cases.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product


def dot(x,y):
    return sum((a*b for a,b in zip(x,y)),F(0))


def cross(x,y):
    return x[0]*y[1]-x[1]*y[0]


def paired_rows(points,axes):
    V=tuple(tuple(F(v) for v in x) for x in points)
    A=tuple(tuple(F(v) for v in a) for a in axes)
    if not V or len(V)%2 or any(len(x)!=2 for x in V) or any(len(a)!=2 for a in A):
        raise ValueError("need a positive even number of planar points and planar axes")
    R=[]
    for a in A:
        q=tuple(sorted(dot(a,x) for x in V))
        R.append((a,tuple(zip(q[::2],q[1::2]))))
    return tuple(R)


def checked(rows):
    R=tuple((tuple(F(x) for x in a),tuple((F(l),F(u)) for l,u in J))
            for a,J in rows)
    if len(R)<2:
        raise ValueError("two nonparallel axes are required")
    k=len(R[0][1])
    if not k or any(len(a)!=2 or not any(a) or len(J)!=k for a,J in R):
        raise ValueError("inconsistent band count or axis")
    if not any(cross(a,b) for (a,_),(b,_) in combinations(R,2)):
        raise ValueError("axes must span the plane")
    for a,J in R:
        if any(l>u for l,u in J) or any(u>l for (_,u),(l,_) in zip(J,J[1:])):
            raise ValueError("each row's closed rank bands must be ordered")
    return R,k


def arrangement_vertices(R):
    lines=sorted({(a,z) for a,J in R for P in J for z in P})
    V=set()
    for (a,l),(b,r) in combinations(lines,2):
        d=cross(a,b)
        if d:
            V.add(((l*b[1]-r*a[1])/d,(a[0]*r-b[0]*l)/d))
    return tuple(sorted(V))


def allowed_cells(rows):
    R,k=checked(rows)
    out={}
    for z in arrangement_vertices(R):
        J=[]
        for a,B in R:
            q=dot(a,z)
            J.append(tuple(r for r,(l,u) in enumerate(B) if l<=q<=u))
        for s in product(*J):
            out.setdefault(s,z)
    return out


def interval_dist(x,l,u):
    return max(F(0),l-x,x-u)


def profile_costs(rows):
    R,k=checked(rows)
    V=arrangement_vertices(R)
    table=[tuple(tuple(interval_dist(dot(a,z),l,u) for l,u in B) for a,B in R)
           for z in V]
    out={}
    for s in product(range(k),repeat=len(R)):
        best=None
        for z,T in zip(V,table):
            c=sum(T[j][r] for j,r in enumerate(s))
            if best is None or c<best[0]:
                best=(c,z)
        out[s]=best
    return out


@dataclass(frozen=True)
class Cover:
    cost: F
    profiles: tuple
    sites: tuple


def cover(profiles,k,m):
    C=[[] for i in range(k)]
    for s,(c,z) in sorted(profiles.items()):
        C[s[0]].append((s,c,z))
    @lru_cache(None)
    def best(r,occ):
        if r==k:
            return Cover(F(0),(),())
        out=None
        for s,c,z in C[r]:
            mask=tuple(1<<q for q in s[1:])
            if any(a&b for a,b in zip(occ,mask)):
                continue
            v=best(r+1,tuple(a|b for a,b in zip(occ,mask)))
            if v is None:
                continue
            val=c+v.cost
            if out is None or val<out.cost:
                out=Cover(val,(s,)+v.profiles,(z,)+v.sites)
        return out
    return best(0,(0,)*(m-1))


def hard_cover(rows):
    R,k=checked(rows)
    J={s:(F(0),z) for s,z in allowed_cells(R).items()}
    return cover(J,k,len(R))


def soft_cover(rows):
    R,k=checked(rows)
    return cover(profile_costs(R),k,len(R))


def endpoint_w1_baseline(rows):
    R,k=checked(rows)
    return sum((u-l for a,J in R for l,u in J),F(0))/k


def example():
    return paired_rows(tuple(enumerate((0,4,2,5,1,3))),
                       ((1,0),(0,1),(1,1),(1,-1)))


def padded_example(k):
    """Separated-band planar obstruction for all k>=3, with k+3 true sites."""
    if int(k)!=k or k<3:
        raise ValueError("need integer k>=3")
    k=int(k)
    A=((1,0),(0,1),(1,1),(1,-1),(1,2),(1,3),(1,4),(2,1),(3,1))
    v=(1,2)
    X=[(F(i),F(y)+F(i,100)) for i,y in enumerate((0,4,2,5,1,3))]
    max_coeff=0
    for a,b,c in combinations(A,3):
        f=(cross(b,c)*dot(a,v),cross(c,a)*dot(b,v),cross(a,b)*dot(c,v))
        assert sum(f)==0 and all(f)
        max_coeff=max(max_coeff,sum(map(abs,f)))
    base=int(max_coeff)+1
    for l in range(k-3):
        z=100*base**l
        X.extend((tuple(F(z*x) for x in v),)*2)
    R=paired_rows(X,A)
    assert all(u<l for a,J in R for (_,u),(l,_) in zip(J,J[1:]))
    return tuple(X),R


if __name__=="__main__":
    R=example()
    print("hard",hard_cover(R))
    z=soft_cover(R)
    print("soft",z)
    print("endpoint W1 optimum",
          endpoint_w1_baseline(R)+2*z.cost/len(R[0][1]))
