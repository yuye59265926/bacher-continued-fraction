"""Robust sparse marginal patching, with exact-TV certificates.

A scope is a sorted coordinate tuple. Each row is a sparse probability law
on value tuples in that order. Python standard library; exact fractions are
recommended. The validation path deliberately checks all projections.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations


def power_scopes(V,k):
    for l in range(min(k,len(V))+1):
        yield from combinations(tuple(V),l)


def project(S,row,T):
    keep=tuple(S.index(i) for i in T)
    out=Counter()
    for x,p in row.items():
        out[tuple(x[j] for j in keep)]+=p
    return dict(out)


def tv(P,Q0):
    return sum(abs(P.get(w,0)-Q0.get(w,0)) for w in P.keys()|Q0.keys())/Q(2)


def patch_bound(q):
    if q<1:
        raise ValueError("support cap must be positive")
    B=[0,0]
    for m in range(2,q+1):
        value=(m+1)*(2*m-1)
        for s in range(2,m+1):
            E=2*s*B[m-s+1]+2*(m-s)+2
            value=max(value,2*((1+s*(m-s))*E+1))
        B.append(value)
    return B[q]


def missing_pair(mu):
    """Return a slot pair not exactly the difference set of two mu atoms."""
    W=[x for x,p in mu.items() if p]
    d=len(W[0])
    used=set()
    for x,y in combinations(W,2):
        J=tuple(j for j,(a,b) in enumerate(zip(x,y)) if a!=b)
        if len(J)==2:
            used.add(J)
    return next((J for J in combinations(range(d),2) if J not in used),None)


def two_projection_bound(mu,nu,pair=None):
    """Certify TV(mu,nu) <= summed TV of the two deleting-one projections."""
    d=len(next(iter(mu)))
    pair=missing_pair(mu) if pair is None else tuple(sorted(pair))
    if pair is None:
        raise ValueError("no certifying slot pair")
    i,j=pair
    if not 0<=i<j<d:
        raise ValueError("invalid slot pair")
    V=tuple(range(d))
    keep=tuple(a for a in V if a not in pair)
    F={}
    for x,p in mu.items():
        if p:
            z=tuple(x[a] for a in keep)
            if z not in F:
                F[z]=set(),set()
            F[z][0].add(x[i]); F[z][1].add(x[j])
    if any(len(a)>1 and len(b)>1 for a,b in F.values()):
        raise ValueError("support fiber is not a row or column star")
    ans=[]
    for a in pair:
        U=tuple(x for x in V if x!=a)
        ans.append(tv(project(V,mu,U),project(V,nu,U)))
    return pair,sum(ans)


def defect(n,q,tables,check_support=True):
    V=tuple(range(n))
    keys=set(power_scopes(V,q+1))
    if set(tables)!=keys:
        raise ValueError("expected all scopes up to min(n,q+1)")
    best=Q(0)
    witness=None
    for S,row in tables.items():
        if (any(len(x)!=len(S) or w<=0 for x,w in row.items())
            or sum(row.values())!=1 or (check_support and len(row)>q)):
            raise ValueError(f"invalid local probability table {S}")
        for T in power_scopes(S,len(S)-1):
            e=tv(project(S,row,T),tables[T])
            if e>best:
                best,witness=e,(S,T)
    return best,witness


def topq(P,q):
    """Keep all but smallest atoms, adding dropped mass to the largest."""
    if len(P)<=q:
        return dict(P)
    xs=sorted(P,key=P.get,reverse=True)
    R={x:P[x] for x in xs[:q]}
    R[xs[0]]+=1-sum(R.values())
    return R


def robust_patch_oracle(n,q,epsilon,read):
    """Use a promised uniform all-projection TV bound, and report queries.

    The oracle need not be exactly consistent. Source tuples are in sorted
    coordinate order. This sparse constructor alone does not audit promises.
    """
    if q<1 or epsilon<0:
        raise ValueError("invalid cap or error")
    cache={}
    def get(S):
        if S not in cache:
            cache[S]=read(S)
        return cache[S]
    def recurse(V,b,e,get0):
        if len(V)<=b+1:
            return dict(get0(V))
        marginal={x:get0((x,)) for x in V}
        mode={x:max(row,key=row.get)[0] for x,row in marginal.items()}
        heavy={x:tuple(a[0] for a,p in row.items() if p>2*e) for x,row in marginal.items()}
        x=max(V,key=lambda j:len(heavy[j]))
        s=len(heavy[x])
        if b==1 or e>=1 or s<=1:
            return {tuple(mode[y] for y in V):Q(1)}
        U=tuple(y for y in V if y!=x)
        raw=Counter()
        for (a,),p in marginal[x].items():
            if a in heavy[x]:
                bc={}
                def child(J):
                    if J not in bc:
                        S=tuple(sorted(J+(x,)))
                        j=S.index(x)
                        cut={v[:j]+v[j+1:]:w for v,w in get0(S).items() if v[j]==a}
                        h=sum(cut.values())
                        if not h:
                            raise ValueError("promised heavy branch vanished")
                        bc[J]={v:w/h for v,w in cut.items()}
                    return bc[J]
                ans=recurse(U,b-s+1,2*e/p,child)
            else:
                ans={tuple(mode[y] for y in U):Q(1)}
            j=V.index(x)
            for y,w in ans.items():
                raw[y[:j]+(a,)+y[j:]]+=p*w
        return topq(raw,b)
    W=recurse(tuple(range(n)),q,Q(epsilon),get)
    return W,tuple(cache)


def robust_patch(n,q,tables,epsilon=None,verify=True):
    if verify:
        e,_=defect(n,q,tables)
        if epsilon is not None and e>epsilon:
            raise ValueError("input exceeds supplied TV defect")
        if epsilon is None:
            epsilon=e
    if epsilon is None:
        raise ValueError("a numerical promise is needed without validation")
    return robust_patch_oracle(n,q,epsilon,tables.__getitem__)


def sparse_comparison(mu,nu,k):
    """Choose a few <=k-coordinate scopes whose TV errors bound global TV.

    Needs k>=min(d,|supp(mu)|). The ghost count in nu controls the number of
    scopes. Under common support cap q and k>=min(d,q+1), the number is at
    most 1+ceil((q-1)/2), unless the full scope is directly available.
    """
    d=len(next(iter(mu)))
    V=tuple(range(d))
    if k>=d:
        return (V,),tv(mu,nu)
    if k<len(mu):
        raise ValueError("need at least the first support size in levels")
    S=set()
    while True:
        Z={}
        pair=None
        T=tuple(sorted(S))
        for x in mu:
            tx=tuple(x[i] for i in T)
            if tx in Z:
                pair=x,Z[tx]
                break
            Z[tx]=x
        if pair is None:
            break
        a,b=pair
        S.add(next(i for i in V if a[i]!=b[i]))
    ghost=[x for x in nu if x not in mu]
    out=[tuple(sorted(S))] if len(ghost)<len(nu) else []
    b=k-len(S)
    for i in range(0,len(ghost),b):
        new=set(S)
        for x in ghost[i:i+b]:
            z=tuple(x[j] for j in T)
            if z in Z:
                new.add(next(j for j in V if x[j]!=Z[z][j]))
        out.append(tuple(sorted(new)))
    return tuple(out),sum(tv(project(V,mu,J),project(V,nu,J)) for J in out)


if __name__=="__main__":
    print("L_1..L_5 =",tuple(patch_bound(q) for q in range(1,6)))
