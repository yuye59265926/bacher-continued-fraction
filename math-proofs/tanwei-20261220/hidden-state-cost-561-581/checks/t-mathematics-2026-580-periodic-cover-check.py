"""Author replay for #580. Put next to periodic_cover.py."""
from fractions import Fraction as F
from math import gcd,lcm
from itertools import product
from periodic_cover import (active_orders,exact_order_components,verify_cover,dual_bound,example,divisors,
                            full_machine,tail_machine,return_gap,fold_period,budget_periods)


def main():
    count=0
    for q,d in product(range(1,13),repeat=2):
        h=[F(j*j-2*j,17) for j in range(d)]
        f=fold_period(h,q)
        L=lcm(q,d)
        assert len(f)==gcd(q,d)
        for r in range(q):
            assert sum(h[k%d] for k in range(r,L,q))*F(q,L)==f[r%len(f)]
            count+=1
    print(count,"exact phase fold comparisons")
    for primes in ((3,5,7),(3,7,11),(5,7,13)):
        p,r,s=primes
        easy,hard,y,approx=example(F(1,2),primes)
        q=len(hard)
        a=[sum(f[j%len(f)] for f in easy) for j in range(q)]
        assert verify_cover(a,easy)==p*r+p*s+r*s
        assert active_orders(a)==active_orders(hard)==(1,p,r,s,p*r,p*s,r*s)
        ords=exact_order_components(hard)
        assert all(sum(v[n] for v in ords.values())==h for n,h in enumerate(hard))
        assert dual_bound(hard,divisors(q)[:-1],y)==F(1,2)
        for n in range(q):
            b=sum(f[n%len(f)] for f in approx)
            assert abs(b/hard[n]-1)==F(1,2)
        assert (q,) not in set(budget_periods(q,q-1))
        assert (p*r,p*s,r*s) in set(budget_periods(q,p*r+p*s+r*s))
    print("three exact period spectra, budgets and dual/positive half-error matches")
    easy,hard,y,approx=example()
    R=F(1,16)
    a=[sum(row[n%len(row)] for row in easy) for n in range(105)]
    (A,Ca),(B,Cb)=full_machine(R,easy),full_machine(R,(hard,))
    app=tail_machine(R,tuple(tuple(Cb*R*f[(j+1)%len(f)] for j in range(len(f))) for f in approx))
    assert len(A[0])==72 and len(B[0])==106 and len(app[0])==72
    for pi,P,labels in (A,B,app):
        assert sum(pi.values())==1
        assert all(sum(row.values())==1 and min(row.values())>=0 for row in P.values())
        assert all(sum(pi[i]*P[i].get(j,0) for i in pi)==x for j,x in pi.items())
    # One complete period plus first repeat checks.
    vals=0
    for n in range(108):
        assert return_gap(A,n)==Ca*R**n*a[n%105]
        assert return_gap(B,n)==Cb*R**n*hard[n%105]
        vals+=2
        if n:
            q=return_gap(app,n)
            assert abs(q/return_gap(B,n)-1)==F(1,2)
            vals+=1
    print(vals,"exact stationary renewal gap checks (72,106,72 states)")
    # Same low orders cannot rescue the hard target: the dual is valid for
    # all proper divisor families at once. The full period defeats it.
    try:
        dual_bound(hard,[105],y)
    except ValueError:
        pass
    else:
        raise AssertionError("full period should invalidate this dual")
    print("dual-scope countercontrol")

if __name__=="__main__":
    main()
