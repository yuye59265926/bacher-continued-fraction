"""#645 author replay; rational route, cutoff and scale controls."""
from fractions import Fraction as Q
from itertools import permutations
from math import factorial
from random import Random
from hessian_transfer_budget import best_box_route,binary_margin


def brute_permanent(M):
    n=len(M)
    return sum(__import__("math").prod(M[i][p[i]] for i in range(n))
               for p in permutations(range(n)))


def path_cost(order,g,f,err,S):
    n=len(f)
    mask=set()
    cost=Q(0)
    for i in order:
        M=[[2*S]*n]+[f[j] if j in mask else g[j] for j in range(n) if i!=j]
        cost+=err[i]*Q(brute_permanent(M),factorial(n))
        mask.add(i)
    return cost


def route_tests():
    rng=Random(645)
    count=0
    for n in range(2,6):
        for _ in range(12):
            g=[[rng.randrange(5) for j in range(n)] for i in range(n)]
            f=[[rng.randrange(5) for j in range(n)] for i in range(n)]
            errors=[Q(rng.randrange(5),rng.randrange(1,6)) for i in range(n)]
            r,R,S=Q(1,7),Q(1,3),Q(2,3)
            out=best_box_route(g,f,errors,r,R,S)
            exp=min(path_cost(order,g,f,errors,S) for order in permutations(range(n)))
            assert path_cost(out["order"],g,f,errors,S)==exp==out["mixed_budget"]
            assert out["mass_error_upper"]==6*exp/(R-r)**2
            count+=1
    # In this case using the smaller slope body first is genuinely useful.
    m=[[8,0],[0,1]]
    t=[[1,0],[0,8]]
    out=best_box_route(m,t,[1,1],1,2,3)
    assert out["order"]==(0,1)
    assert path_cost((1,0),m,t,[1,1],3)>out["mixed_budget"]
    print(f"{count} exact DP-vs-enumeration paths; 1 strict order gain")


def cutoff_and_flat():
    for j in range(1001):
        s=Q(j,1000)
        radial=-60*s*(1-s)*(1-2*s)
        angular_bound=30*s*(1-s)**2
        assert abs(radial)<=6 and angular_bound<=6
    # Source model #644: R=32/m, mass lower > 151/256 * 2^(-4m^2).
    # Perturbation: e <= 2 exp(-(6R)^(-4)) and slope bound 4; hence
    # transfer error <= (1152/R) 2^(-floor((6R)^(-4))).
    for m in (2**17,2**18,2**19,2**20,2**21,2**22):
        R=Q(32,m)
        F=(1/(6*R))**4
        F=F.numerator//F.denominator
        assert binary_margin(Q(151,512),4*m*m,1152/R,F)
    rng=Random(646)
    for _ in range(120):
        l,u=Q(rng.randrange(0,45),rng.randrange(1,20)),Q(
            rng.randrange(0,45),rng.randrange(1,20))
        e,f=rng.randrange(-40,40),rng.randrange(-40,40)
        assert binary_margin(l,e,u,f)==(l*Q(2)**(-e)>u*Q(2)**(-f))
    assert not binary_margin(1,10**12,2,10**12+1)  # equal, not strict
    assert binary_margin(1,10**12,2,10**12+10)
    print("1001 cutoff points, 6 superflat mass margins, 122 binary comparisons")


if __name__=="__main__":
    route_tests()
    cutoff_and_flat()

