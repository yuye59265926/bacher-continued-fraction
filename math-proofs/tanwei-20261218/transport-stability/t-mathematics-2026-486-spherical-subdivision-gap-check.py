#!/usr/bin/env python3
"""Author replay for TV #486, import spherical_subdivision_bounds.py in transfer-tools."""
from fractions import Fraction as F
from itertools import combinations, product
from math import acos, pi, sqrt
from spherical_subdivision_bounds import certificate

def arc(theta): 
    t=theta%2
    return min(t,2-t)

def theta_checks():
    n=0
    for lengths in [(1,2),(1,3,2,4),(2,2,3,4,5),(1,2,3,4,6)]:
        for signs in product((-1,1),repeat=len(lengths)):
            E=[(0,1,s,r) for s,r in zip(signs,lengths)]
            B=certificate(2,E)
            x=B["theta_optimal_terminal_difference_pi"]
            k=B["theta_exact_coefficient_pi2"]
            assert certificate(2,E,[0,x])["phase_upper_coefficient_pi2"]==k
            grid=[F(i,11) for i in range(12)]+[x]
            assert min(certificate(2,E,[0,y])["phase_upper_coefficient_pi2"] for y in grid)==k
            for L in (25,81,271):
                total=F(0)
                for s,r in zip(signs,lengths):
                    m=L*r
                    if (-1)**m!=s: m+=1
                    delta=(x+(s==-1))%2
                    if delta>1: delta-=2
                    phi=[F(j)+F(j,m)*delta for j in range(m+1)]
                    assert (phi[-1]-x)%2==0
                    d=[arc(phi[j+1]-phi[j]+1) for j in range(m)]
                    assert all(z==abs(delta)/m for z in d)
                    total+=sum(z*z for z in d)*L/16
                truth=sum(arc(x+(s==-1))**2/(16*r) for s,r in zip(signs,lengths))
                assert 0<=truth-total<=truth/L
                n+=1
    return n

def k4_checks():
    E=[(a,b,-1,1) for a,b in combinations(range(4),2)]
    polys=[]
    for tri in combinations(range(4),3):
        es=[e for e,(a,b,s,r) in enumerate(E) if a in tri and b in tri]
        polys.append((es,F(1,2)))
    q=certificate(4,E,[0,F(1,2),1,F(3,2)],polys)
    assert q["phase_upper_coefficient_pi2"]==F(1,16)
    assert q["cycle_lower_coefficient_pi2"]==F(1,24)
    eps=F(9,355216)
    assert (F(9,32)/F(447,8))**2==eps
    E0=3*acos(F(1,3))**2/8
    E1=3*acos(sqrt(F(2,3))*(1-eps))**2/2
    assert E0+6e-5<E1<E0+7e-5<pi*pi/16
    S=[s for s in product((-1,1),repeat=4) if sum(s)==0]
    for i,j in combinations(range(4),2):
        assert sum(F(s[i]*s[j],len(S)) for s in S)==F(-1,3)
        assert sum(F((s[i]-s[j])**4,len(S))*F(3,8)**3 for s in S)==F(9,16)
    rng=[F(i,5) for i in range(-5,6)]
    sweeps=0
    for x,y,z in product(rng,repeat=3):
        w=-(x+y+z)
        if abs(w)>1:continue
        v=(x,y,z,w);S2=sum(q*q for q in v);S4=sum(q**4 for q in v)
        assert sum((a-b)**4 for a,b in combinations(v,2))==4*S4+3*S2*S2
        sweeps+=1
    return sweeps,E0,E1

def run():
    n=theta_checks(); s,e0,e1=k4_checks()
    # The cone of cycle certificates does not silently allow repeated/invalid cycles.
    for E,C in [([(0,1,1,1),(0,1,-1,1)], [([0,1],2)]),
                ([(0,1,1,1),(0,1,1,1)], [([0,1],1)])]:
        try: certificate(2,E,cycle_packing=C)
        except ValueError: pass
        else: raise AssertionError("invalid cycle accepted")
    print(n,"exact theta/signed subdivision controls and",s,"exact quartic identities.")
    print("K4: covariance",e0,"strict lower",e1,"rank-two",pi*pi/16)
if __name__=="__main__":
    run()
