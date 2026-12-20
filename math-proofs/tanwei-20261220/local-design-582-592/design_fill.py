"""Higher-order weighted design plus tuple fill for #583.

Exact rational certificates. A weighted r-block t-design with total mass
one determines the baseline of the Boolean profile. Fill uncovered
(t+1)-tuples by small tables; no full CRT-period array is needed.
"""
from fractions import Fraction as F
from itertools import combinations,permutations
from math import comb,prod,isqrt


def _bin(n,k):
    return comb(n,k) if 0<=k<=n else 0


def _valid(m,r,t):
    if not (type(m)==type(r)==type(t)==int and 1<=t<=r-2 and m>=r+t):
        raise ValueError("expected 1<=t<=r-2 and m>=r+t")


def lam(m,r,i):
    return F(comb(r,i),comb(m,i))


def profile(m,r,t,j,B=None):
    _valid(m,r,t)
    if type(j)!=int or not 0<=j<=m:
        raise ValueError("invalid Hamming weight")
    B=lam(m,r,t) if B is None else F(B)
    if B<lam(m,r,t):
        raise ValueError("this certificate uses B>=lambda_t")
    return sum((-1)**i*lam(m,r,i)*_bin(j,i) for i in range(t+1))+B*_bin(j,t+1)


def design(m,r,t,weights):
    """Validate exact positive-support weighted t-design, mass one."""
    _valid(m,r,t)
    a={}
    for S,x in weights.items():
        S=tuple(sorted(S))
        x=F(x)
        if len(S)!=r or len(set(S))!=r or S[0]<0 or S[-1]>=m or x<0:
            raise ValueError("invalid block or weight")
        if x:
            if S in a:
                raise ValueError("duplicate block")
            a[S]=x
    if sum(a.values())!=1:
        raise ValueError("baseline weights must sum to one")
    want=lam(m,r,t)
    incidence={J:F(0) for J in combinations(range(m),t)}
    for S,x in a.items():
        for J in combinations(S,t):
            incidence[J]+=x
    if any(x!=want for x in incidence.values()):
        raise ValueError("not t-balanced")
    return a


def _validate_primes(primes,t):
    ps=tuple(primes)
    if len(set(ps))!=len(ps) or any(type(p)!=int or p<=t+2 or
                                    any(p%d==0 for d in range(2,1+isqrt(p)))
                                    for p in ps):
        raise ValueError("need distinct primes >t+2")
    return ps


def cost(primes,r,t,weights):
    ps=_validate_primes(primes,t)
    a=design(len(ps),r,t,weights)
    seen={J for S in a for J in combinations(S,t+1)}
    missing=tuple(J for J in combinations(range(len(ps)),t+1) if J not in seen)
    return sum(prod(ps[j] for j in S) for S in a)+sum(prod(ps[j] for j in J) for J in missing),missing


def compile_tables(primes,r,t,weights,B=None):
    """Return local tables encoded as baseline and tuple coefficients."""
    ps=_validate_primes(primes,t)
    m=len(ps)
    a=design(m,r,t,weights)
    B=lam(m,r,t) if B is None else F(B)
    C,missing=cost(ps,r,t,a)
    if B<lam(m,r,t):
        raise ValueError("needs B>=lambda_t")
    a.update({J:F(0) for J in missing})
    b={S:{J:x for J in combinations(S,t+1)} for S,x in a.items()}
    for J in combinations(range(m),t+1):
        choices=[S for S in a if J in b[S]]
        rem=B-sum(b[S][J] for S in choices)
        if rem<0 or not choices:
            raise ArithmeticError("invalid tuple allocation")
        b[choices[0]][J]+=rem
    return C,{S:(prod(ps[i] for i in S),v,b[S]) for S,v in a.items()}


def eval_tables(t,tables,ones):
    ones=set(ones)
    return sum(a*sum((-1)**i*_bin(len(ones.intersection(S)),i) for i in range(t+1))+
               sum(x for J,x in b.items() if all(j in ones for j in J))
               for S,(period,a,b) in tables.items())


def labeled_fano():
    """All labelled seven-point STSs via exact remaining-pair recursion."""
    pairs=frozenset(combinations(range(7),2))
    def rec(todo,chosen):
        if not todo:
            yield tuple(sorted(chosen))
            return
        a,b=min(todo)
        for c in range(7):
            if c in (a,b):
                continue
            T=tuple(sorted((a,b,c)))
            links=frozenset(combinations(T,2))
            if links<=todo:
                yield from rec(todo-links,chosen+(T,))
    yield from rec(pairs,())


def fano_minimum(primes):
    """Exact r=4,t=2,m=7 candidate + checks excluding larger supports/orders."""
    ps=_validate_primes(primes,2)
    if len(ps)!=7:
        raise ValueError("expected seven primes")
    best=None
    winners=[]
    entries=0
    for lines in labeled_fano():
        blocks={tuple(i for i in range(7) if i not in line):F(1,7) for line in lines}
        val,missing=cost(ps,4,2,blocks)
        if set(missing)!=set(lines):
            raise ArithmeticError("bad Fano complement shadow")
        entries+=1
        if best is None or val<best:
            best=val
            winners=[lines]
        elif val==best:
            winners.append(lines)
    floor=8*prod(sorted(ps)[:4])
    cutoff=prod(sorted(ps)[:5])
    return {"candidate":best,"winners":tuple(winners),"cases":entries,
            "larger_support_floor":floor,"higher_order_cutoff":cutoff,
            "global_certified":best<min(floor,cutoff)}


def plane_split(primes,u):
    """Two separated state-budget bounds conditional on plane existence."""
    ps=_validate_primes(primes,2)
    if type(u)!=int or u<2 or len(ps)!=u*u+u+1:
        raise ValueError("expected u>=2 and u^2+u+1 primes")
    m,r=len(ps),u*u
    a=m*max(ps)**r+comb(m,3)*max(ps)**3
    b=min((m+1)*min(ps)**r,min(ps)**(r+1))
    return {"plane_yes_at_most":a+1,"plane_no_at_least":b+1,"separated":a<b}


def prime_plane_complements(p):
    """Explicit projective plane over a small prime field; complement blocks."""
    if type(p)!=int or p<2 or any(p%d==0 for d in range(2,1+isqrt(p))):
        raise ValueError("expected a prime plane order")
    from itertools import product
    points=[v for v in product(range(p),repeat=3) if next((x for x in v if x),0)==1]
    m=len(points)
    a={}
    for normal in points:
        S=tuple(i for i,x in enumerate(points) if sum(v*u for v,u in zip(normal,x))%p)
        a[S]=F(1,m)
    return points,design(m,p*p,2,a)


def main():
    ps=(1009,1013,1019,1021,1031,1033,1039)
    x=fano_minimum(ps)
    print(x)
    print("minimum stationary HMM at threshold",x["candidate"]+1 if x["global_certified"] else "not certified")


if __name__=="__main__":
    main()
