"""Positive periodic covers and renewal realizations (#580).

Input profiles have exact rational weights. A positive cover is a sum of
nonnegative profiles on specified divisors of a common period. Routines
verify a submitted cover or dual witness; they do not solve arbitrary
nonnegative cover minimization.
"""
from fractions import Fraction as F
from itertools import combinations
from math import gcd,isqrt,prod


def divisors(q):
    if type(q)!=int or q<1:
        raise ValueError("need a positive integral period")
    return tuple(d for d in range(1,q+1) if q%d==0)


def exact_order_components(h):
    """Fourier projection by exact character order, over the rationals."""
    h=tuple(F(x) for x in h)
    q=len(h)
    out={}
    for d in divisors(q):
        base=[sum(h[j] for j in range(i,q,d))*F(d,q) for i in range(d)]
        out[d]=tuple(base[j%d]-sum(f[j] for e,f in out.items() if d%e==0)
                     for j in range(q))
    return out


def fold_period(profile,q):
    """Average a periodic contribution on progressions modulo q."""
    profile=tuple(map(F,profile))
    if not profile or type(q)!=int or q<1:
        raise ValueError("need positive periods")
    d=gcd(len(profile),q)
    return tuple(F(d,len(profile))*sum(profile[r::d]) for r in range(d))


def budget_periods(q,N):
    """Enumerate divisor antichains fitting the recurrent-state budget."""
    if type(N)!=int or N<0:
        raise ValueError("need nonnegative integer budget")
    ds=[d for d in divisors(q) if d<=N]
    def search(j,chosen,left):
        yield chosen
        for i in range(j,len(ds)):
            d=ds[i]
            if d<=left and all(d%e for e in chosen):
                yield from search(i+1,chosen+(d,),left-d)
    yield from search(0,(),N)


def active_orders(h):
    return tuple(d for d,v in exact_order_components(h).items() if any(v))


def verify_cover(h,components):
    """Check nonnegative periodic sum; return its nominal recurrent cost."""
    h=tuple(map(F,h))
    components=[tuple(map(F,row)) for row in components]
    q=len(h)
    if q<1 or any(not row or min(row)<0 or q%len(row) for row in components):
        raise ValueError("components must be nonnegative on divisors of q")
    if any(sum(row[j%len(row)] for row in components)!=x for j,x in enumerate(h)):
        raise ValueError("cover does not add up")
    return sum(len(row) for row in components if any(row))


def dual_bound(h,periods,y):
    """Check nonnegative dual residues and return a relative-error lower bound.

    Applies to any nonnegative sum of profiles on the submitted periods.
    An optimizer might use other periods; this does not enumerate budgets.
    """
    h=tuple(map(F,h))
    y=tuple(map(F,y))
    periods=tuple(periods)
    q=len(h)
    if len(y)!=q or not q or min(h)<=0 or not any(y):
        raise ValueError("need a positive target and a nonzero signed witness")
    if any(type(d)!=int or d<1 or q%d for d in periods):
        raise ValueError("invalid divisor")
    if any(sum(y[j] for j in range(i,q,d))<0 for d in periods for i in range(d)):
        raise ValueError("dual residue has negative mass")
    return max(F(0),-sum(x*t for x,t in zip(h,y))/sum(x*abs(t) for x,t in zip(h,y)))


def _compile_tail(R,components,g0=None):
    """Components f_d produce g[n+1] = R**n sum f_d[n mod d]."""
    R=F(R)
    comps=[tuple(map(F,v)) for v in components]
    if not 0<R<1 or any(not v or min(v)<0 for v in comps):
        raise ValueError("invalid rate or components")
    comps=[f for f in comps if any(f)]
    P={0:{}}
    labels={0:1}
    visits={}
    base=1
    for f in comps:
        d=len(f)
        H=[sum(R**j*f[(i+j)%d] for j in range(d))/(1-R**d) for i in range(d)]
        P[0][base]=H[0]
        for i in range(d):
            P[base+i]={0:f[i]/H[i],base+(i+1)%d:R*H[(i+1)%d]/H[i]}
            labels[base+i]=0
            visits[base+i]=R**i*H[i]/(1-R**d)
        base+=d
    m=sum(P[0].values())
    g=1-m if g0 is None else F(g0)
    if g<0 or g+m!=1:
        raise ValueError("nonnegative zero-gap mass is inconsistent with tail")
    P[0][0]=g
    total=1+sum(visits.values())
    pi={0:1/total,**{i:w/total for i,w in visits.items()}}
    return pi,P,labels


def full_machine(R,components):
    """Stationary renewal with gap g[n] proportional to R**n sum f_d[n mod d]."""
    R=F(R)
    comps=[tuple(map(F,row)) for row in components]
    if not 0<R<1 or any(not f or min(f)<0 for f in comps):
        raise ValueError("invalid rate or components")
    S=sum(sum(R**i*x for i,x in enumerate(f))/(1-R**len(f)) for f in comps)
    if not S:
        raise ValueError("need a nontrivial gap law")
    scaled=[tuple(R*f[(i+1)%len(f)]/S for i in range(len(f))) for f in comps]
    return _compile_tail(R,scaled),1/S


def tail_machine(R,components):
    """Keep prescribed g[n+1], normalize by putting leftover mass at n=0."""
    return _compile_tail(R,components)


def return_gap(machine,n):
    """Number of zeros before next 1, conditioned on marker now."""
    pi,P,labels=machine
    p=sum(v for i,v in pi.items() if labels[i]==1)
    v={i:x/p for i,x in pi.items() if labels[i]==1}
    if type(n)!=int or n<0 or not p:
        raise ValueError("expected n>=0 and positive marker")
    for _ in range(n):
        out={}
        for i,x in v.items():
            for j,u in P[i].items():
                if labels[j]==0:
                    out[j]=out.get(j,F(0))+x*u
        v=out
    return sum(x*u for i,x in v.items() for j,u in P[i].items() if labels[j]==1)


def _example_primes(primes):
    p=tuple(sorted(primes))
    if len(p)!=3 or len(set(p))!=3 or any(
        type(t)!=int or t<3 or any(t%d==0 for d in range(2,1+isqrt(t))) for t in p):
        raise ValueError("need three distinct odd primes")
    return p


def example(eps=F(1,2),primes=(3,5,7)):
    p=_example_primes(primes)
    eps=F(eps)
    if not 0<eps<2:
        raise ValueError("expected 0<eps<2")
    q=prod(p)
    pairs=tuple(combinations(p,2))
    def s(n,t):
        return 1 if n%t==0 else -1
    e=tuple(tuple(F(2+s(n,i)*s(n,j)) for n in range(i*j)) for i,j in pairs)
    f=tuple(1+eps+sum(s(n,i)*s(n,j) for i,j in pairs) for n in range(q))
    a=eps*(4+eps)/(2+2*eps)
    approx=tuple(tuple(a if s(n,i)==s(n,j) else F(0) for n in range(i*j)) for i,j in pairs)
    y=[F(0)]*q
    y[0]=-1
    for t in p:
        y[q//t]=1
    return e,f,tuple(y),approx


def main():
    easy,hard,y,approx=example()
    q=len(hard)
    z=tuple(sum(row[i%len(row)] for row in easy) for i in range(q))
    print("period",q,"active orders",active_orders(hard))
    print("easy cover",verify_cover(z,easy),"hard-cover obstruction",
          dual_bound(hard,divisors(q)[:-1],y))
    for name,c in [("easy",easy),("frustrated",(hard,))]:
        H,C=full_machine(F(1,16),c)
        print(name,"stationary HMM states",len(H[0]))


if __name__=="__main__":
    main()
