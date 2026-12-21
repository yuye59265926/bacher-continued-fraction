"""Author checks of #752, Python >=3.10, standard library.

Adjacent A275 t-tool-2026-cut-run-budget.py; A273 t-tool-2026-cut-shell-design.py
is only used for cross-checking the analytic optimum.
"""
from collections import Counter
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, product
from math import comb, gcd, lcm
from pathlib import Path
from sys import modules


def local(name,f):
    if name in modules:
        return modules[name]
    spec=spec_from_file_location(name,Path(__file__).with_name(f))
    m=module_from_spec(spec)
    modules[name]=m
    spec.loader.exec_module(m)
    return m


T=local("a275","t-tool-2026-cut-run-budget.py")
R=local("a273","t-tool-2026-cut-shell-design.py")


def check_gram(n,s,V):
    s=tuple((set(X),b) for X,b in s)
    E=tuple(combinations(range(n),2))
    N=sum(b for X,b in s)
    masks=[([int((i in X)!=(j in X)) for i,j in E],b) for X,b in s]
    G=tuple(tuple(sum(b*x[i]*x[j] for x,b in masks) for j in range(len(E)))
            for i in range(len(E)))
    assert all(G[i][j]==N*V*(1+int(i==j)) for i in range(len(E)) for j in range(len(E)))
    return G


def nine():
    q=T.nine_minimum_schedule()
    assert sum(b for X,b in q)==234 and T.budget_divisor(9)==78
    assert Counter({k:sum(b for X,b in q if len(X)==k) for k in (3,4)})=={3:180,4:54}
    assert T.verify_schedule(9,q)
    G=check_gram(9,q,F(10,39))
    assert {a for row in G for a in row}=={60,120}
    # Explicit anchored 4-bit local marginal counts.
    for U in combinations(range(1,9),4):
        hist=Counter()
        for S,b in q:
            hist[tuple((u in S)!=(0 in S) for u in U)]+=b
        assert hist[(False,)*4]==9
        assert all(hist[p]==15 for p in product((False,True),repeat=4) if any(p))
    # Change one measured cut to a different cut of the same size, preserving
    # both shell counts and N. Arithmetic alone no longer diagnoses failure.
    a=list(q)
    X,b=a[0]
    Y=next(S for S in combinations(range(9),len(X)) if S!=X)
    a[0]=(X,b-1)
    a.append((Y,1))
    assert not T.verify_schedule(9,a)
    # Exhaust the positive local cases in the h=1,2 obstruction proof:
    # each triple t must admit a partition of 3*t into incident positive
    # multiplicities, every part >=4-h while all 4 triples are positive.
    def compositions(total,minimum):
        if total==0:
            return [()]
        return [(k,)+rest for k in range(minimum,total+1)
                for rest in compositions(total-k,minimum)]
    for h in (1,2):
        for vals in product(range(1,h+1),repeat=4):
            b=sum(vals)-h
            if all(any(b in z for z in compositions(3*t,4-h)) for t in vals):
                assert b%3==0
        assert 8*h%3
    return len(q),sum(b for X,b in q)


def other_and_arithmetic():
    for n in (5,6,7,8,10,11):
        D=T.budget_divisor(n)
        shells,V=T.relaxed(n)
        u=tuple((S,(p*D/comb(n,k)).numerator)
                for k,p in shells for S in combinations(range(n),k))
        assert all((p*D/F(comb(n,k))).denominator==1 for k,p in shells)
        assert T.verify_schedule(n,u)
        check_gram(n,u,V)
    assert T.budget_divisor(10)==330
    assert lcm((T.relaxed(10)[1]/4).denominator,
               *(p.denominator for k,p in T.relaxed(10)[0]))==110
    for n in range(5,301):
        t=R.optimal_design(n)
        assert T.relaxed(n)==(t.shells,t.value)
        d=T.budget_divisor(n)
        assert all((q*d).denominator==1 for q in T.budget_conditions(n).values())
        assert lcm(*((p/F(comb(n,k))).denominator
                    for k,p in t.shells))%d==0
    for s in range(1,301):
        n=s*s+4
        Du=s**4+7*s*s-4*s+14
        P=(2*s+1)*(s*s-s+2)*(s*s+s+6)
        M=(s*s-s+2)*(s*s-s+4)*(s*s+s+4)*(s*s+s+6)
        z=T.budget_divisor(n)
        D=16*n*(n-1)*Du
        assert T.relaxed(n)[0][0][1]==F(P,2*(s+1)*Du)
        assert T.relaxed(n)[1]/4==F(M,D)
        # Integer evaluation gcd bounds via small remainders in the proof.
        assert D%gcd(D,s+1)==0 and 8320%gcd(D,s+1)==0
        assert (4*4*4*12*8*4*4*8)%gcd(M,n*(n-1))==0
        assert (4*76*60*4)%gcd(M,Du)==0
        assert (16*(4*4*4*12*8*4*4*8)*4*76*60*4)%gcd(M,D)==0
        assert z>=lcm(F(M,D).denominator,(s+1)//gcd(s+1,24))
    return 296,300


if __name__=="__main__":
    print("PASS n=9 exact witness and h=1,2 local restrictions:",nine())
    print("PASS exact small schedules, analytic cross-check and gcd family:",other_and_arithmetic())
