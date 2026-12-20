"""Fractional-matching plus pair-fill certificates for #582.

Data are rational. Uses a finite exact search only for small CRT instances;
best_partition() uses the cheaply certifiable divisible case. Returned
cost is scalar gap core states; add one marker for the renewal compiler.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb,isqrt,prod


def _validate(primes,r):
    ps=tuple(primes)
    if (type(r)!=int or not 3<=r<len(ps) or len(set(ps))!=len(ps) or
        any(type(p)!=int or p<3 or any(p%d==0 for d in range(2,isqrt(p)+1)) for p in ps)):
        raise ValueError("need distinct odd primes and 3<=r<m")
    return ps


def fractional(m,r,weights):
    """Validate a positive-support rational fractional perfect matching."""
    f={}
    for edge,w in weights.items():
        e=tuple(sorted(edge))
        w=F(w)
        if len(e)!=r or len(set(e))!=r or e[0]<0 or e[-1]>=m or w<0:
            raise ValueError("incorrect edge or weight")
        if w:
            if e in f:
                raise ValueError("duplicate edge")
            f[e]=w
    if any(sum(w for S,w in f.items() if i in S)!=1 for i in range(m)):
        raise ValueError("vertex degrees must all be one")
    return f


def pair_fill(m,edges):
    covered={p for S in edges for p in combinations(S,2)}
    return tuple(p for p in combinations(range(m),2) if p not in covered)


def cost(primes,r,weights):
    ps=_validate(primes,r)
    f=fractional(len(ps),r,weights)
    missing=pair_fill(len(ps),f)
    return sum(prod(ps[i] for i in S) for S in f)+sum(ps[i]*ps[j] for i,j in missing),missing


def tables(primes,r,eps,weights):
    """Compressed local polynomials for exact edge or optimal below-edge error.

    Each table is (period, a, b_by_pair), value a*(1-|Y|)+sum_{pair subset Y} b.
    """
    ps=_validate(primes,r)
    m=len(ps)
    eps=F(eps)
    threshold=F(m,r)-1
    if eps==threshold:
        E=F(0)
    elif 0<eps<=1 and eps<threshold:
        E=(F(m-r)-r*eps)/(F(m-r)+(2*m-r)*eps)
    else:
        raise ValueError("need exact edge or below-edge 0<epsilon<=1")
    f=fractional(m,r,weights)
    C,missing=cost(ps,r,f)
    D=1-E
    gamma=F(r,m)*D*(1+eps)
    a={S:gamma*w for S,w in f.items()}
    a.update({p:F(0) for p in missing})
    b={S:{p:v for p in combinations(S,2)} for S,v in a.items()}
    for p in combinations(range(m),2):
        holders=[S for S in a if p in b[S]]
        rem=2*D-sum(a[S] for S in holders)
        if not holders or rem<0:
            raise ArithmeticError("impossible pair allocation")
        b[holders[0]][p]+=rem
    out={S:(prod(ps[i] for i in S),a[S],b[S]) for S in a}
    return E,C,out


def evaluate(tables,ones):
    y=set(ones)
    out=F(0)
    for S,(_,a,b) in tables.items():
        U=y.intersection(S)
        out+=a*(1-len(U))+sum(v for (i,j),v in b.items() if i in U and j in U)
    return out


def _unique(m,edges):
    """One full-column-rank solution of the incidence equation, if positive."""
    n=len(edges)
    A=[[F(i in S) for S in edges]+[F(1)] for i in range(m)]
    for j in range(n):
        h=next((i for i in range(j,m) if A[i][j]),None)
        if h is None:
            return None
        A[j],A[h]=A[h],A[j]
        d=A[j][j]
        A[j]=[a/d for a in A[j]]
        for i in range(m):
            if i!=j and (d:=A[i][j]):
                A[i]=[x-d*y for x,y in zip(A[i],A[j])]
    if any(row[-1] for row in A[n:]):
        return None
    vals=[row[-1] for row in A[:n]]
    return dict(zip(edges,vals)) if min(vals)>0 else None


def exhaustive(primes,r,max_families=100000):
    """Exact weighted r-local optimizer by independent supports (small only)."""
    ps=_validate(primes,r)
    m=len(ps)
    S=list(combinations(range(m),r))
    sizes=tuple(range((m+r-1)//r,min(m,len(S))+1))
    total=sum(comb(len(S),k) for k in sizes)
    if total>max_families:
        raise ValueError("search exceeds the requested exact-family budget")
    weights=None
    best=None
    checked=0
    for k in sizes:
        for F0 in combinations(S,k):
            price=sum(prod(ps[i] for i in S) for S in F0)
            if best is not None and price>=best:
                continue
            checked+=1
            w=_unique(m,F0)
            if w is not None:
                C,_=cost(ps,r,w)
                if best is None or C<best:
                    best,weights=C,w
    return {"cost":best,"weights":weights,"solved_systems":checked,"search_space":total,
            "global_by_period_cutoff":best<prod(sorted(ps)[:r+1])}


def partitions(items,r):
    if not items:
        yield ()
        return
    i=items[0]
    for A in combinations(items[1:],r-1):
        S=(i,)+A
        rest=tuple(v for v in items[1:] if v not in A)
        for B in partitions(rest,r):
            yield (S,)+B


def best_partition(primes,r):
    """Exhaust partitions; certify no more-support change by explicit cost floor."""
    ps=_validate(primes,r)
    m=len(ps)
    if m%r:
        raise ValueError("r must divide m")
    best=None
    ws=None
    cnt=0
    for P in partitions(tuple(range(m)),r):
        cnt+=1
        w=dict.fromkeys(P,F(1))
        C,_=cost(ps,r,w)
        if best is None or C<best:
            best,ws=C,w
    floor=(m//r+1)*prod(sorted(ps)[:r])
    return {"cost":best,"weights":ws,"partitions":cnt,"extra_support_floor":floor,
            "optimal_r_local":best<floor,
            "global_by_both_cutoffs":best<min(floor,prod(sorted(ps)[:r+1]))}


def main():
    ps=(97,101,103,107,109,113)
    A=best_partition(ps,3)
    E,C,_=tables(ps,3,F(1,4),A["weights"])
    print("core",C,"states",C+1,"sharp error",E,
          "certified global cover",A["global_by_both_cutoffs"])

if __name__=="__main__":
    main()
