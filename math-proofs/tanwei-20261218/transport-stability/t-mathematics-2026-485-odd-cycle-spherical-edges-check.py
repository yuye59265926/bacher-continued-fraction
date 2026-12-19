#!/usr/bin/env python3
"""Author replay for TV #485, using beta_edge_coupling from transfer-tools."""
from fractions import Fraction as F
from itertools import combinations, product
from math import cos, sin, sqrt, pi
from beta_edge_coupling import certificate, odd_cycle, samples_from

def yu_oh():
    V=[(1,0,0),(0,1,0),(0,0,1)]
    V += [(0,1,s) for s in (-1,1)]
    V += [(1,0,s) for s in (-1,1)]
    V += [(1,s,0) for s in (-1,1)]
    V += [(1,a,b) for a,b in product((-1,1),repeat=2)]
    n=len(V)
    E=[(i,j) for i,j in combinations(range(n),2) if sum(a*b for a,b in zip(V[i],V[j]))==0]
    assert len(V)==13 and len(E)==24
    cuts=[0]*5
    for mask in range(1<<n):
        if any((mask>>i)&(mask>>j)&1 for i,j in E):continue
        p=(mask%512).bit_count()
        q=(mask>>9).bit_count()
        assert 3*p+2*q<=11
        cuts[q]=max(cuts[q],p)
    assert cuts==[3,3,2,1,1]
    assert F(35,11)>3
    return E

def dirichlet_controls():
    c=0
    for d in range(3,26,2):
        n,E,cover=odd_cycle(d)
        B=certificate(n,E,cover)
        assert B["b"]==F(2*d,d-1)
        for i,j in E:
            pars=B["parameters"]
            bins=[sum((q for I,q in pars if (i in I,j in I)==(x,y)),F(0))
                  for x,y in [(True,False),(False,True),(False,False),(True,True)]]
            assert bins==[F(1,2),F(1,2),B["b"]/2-1,0]
            c+=1
        for y in samples_from(B,3,seed=d):
            assert all(y[i]*y[i]+y[j]*y[j] <= float(B["b"])+1e-10 for i,j in E)
    n,E,cover=odd_cycle(5)
    R=certificate(n,E,[[I,w*2] for I,w in cover],6)
    assert R["b"]==6 and R["cover_weight"]==5 and sum(z for I,z in R["parameters"] if not I)>=F(1,2)
    for k in range(1,5):
        n,E,cover=odd_cycle(5)
        E += [(i,j) for j in range(n,n+k) for i in range(j)]
        cover += [[[i],F(1)] for i in range(n,n+k)]
        J=certificate(n+k,E,cover)
        assert J["b"]==F(5,2)+k
        test=[0,1]+list(range(n,n+k))
        # Each clique vertex aggregates disjoint gamma parameters.
        for j in test:
            assert sum(w for I,w in J["parameters"] if j in I)==F(1,2)
        assert all(len(set(I)&set(test))<=1 for I,w in J["parameters"])
    return c

def sin_int(cap,exp,N=18000):
    # Flatten endpoint singularity exactly before quadrature.
    q=1/(exp+1)
    def f(x):
        t=cap*x**q
        return (sin(t)/t)**exp if t else 1.0
    a=sum((4 if j%2 else 2)*f(j/N) for j in range(1,N))
    return (f(0)+f(1)+a)*cap**(exp+1)*q/(3*N)

def tail(b,N):
    return sin_int(pi/4,b-2,N)/sin_int(pi/2,b-2,N)

def tail_controls():
    g=sum((-1)**k/(2*k+1)**2 for k in range(20000))
    est=[]
    for d in (5,11,51,201,1001):
        lo,hi=2,2*d/(d-1)
        for _ in range(32):
            x=(lo+hi)/2
            if tail(x,1800)>(d-1)/(2*d):lo=x
            else:hi=x
        assert lo>2 and hi<=2*d/(d-1)
        est.append(d*((lo+hi)/2-2))
    assert abs(est[-1]-pi/(2*g))<.004
    return est,pi/(2*g)

def cycle_transport():
    ratios=[]
    for d in (5,11,23,51,101,1001,10001):
        t=sin(pi/(2*d)); delta=pi/(2*d)
        # Evaluate radial cost stably, squaring a difference via the conjugate.
        mass=curve=0
        N=8192
        for j in range(N):
            alpha=2*pi*j/N
            u=2*t*cos(alpha)
            r=sqrt(2+u)
            curve+=u*u/(r+sqrt(2))**2/N
            mass+=sqrt(1-t*t)/(1-t*t*sin(2*alpha)**2)/N
        assert abs(mass-1)<1e-12
        upper=curve+sqrt(2)*sqrt(2+2*t)*(2*pi*t*t/(1-t*t))**2
        raw=8*sin(delta/4)**2
        eta=d**(-1/3)
        lo=2*(2*sin(pi/(2*d))**2)*max(0,F(1,2)-d*raw/(eta*eta))/(2*sqrt(2)+eta)**2
        assert lo<=curve<=upper and curve<=raw
        ratios.append((d,d*d*lo,d*d*curve,d*d*upper))
    assert abs(ratios[-1][2]-(pi*pi/16))<1e-6
    return ratios

def run():
    print("Yu–Oh exact 13-ray/24-edge fraction-color dual:",len(yu_oh()),"edges")
    print("Exact Dirichlet aggregation checks:",dirichlet_controls(),"odd-cycle edge checks, 4 joins.")
    v,k=tail_controls()
    print("Tail d*(b_tail-2):",[round(x,6) for x in v],"limit",round(k,6))
    print("Transport d²*(lower, radial upper part, upper):",cycle_transport())
if __name__=="__main__":
    run()
