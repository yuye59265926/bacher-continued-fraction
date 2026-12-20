"""Author replay #600/A123. Companion adaptive_tomo.py."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial
from random import Random

from adaptive_tomo import (dot,grid_from_marginals,grid_probe,mean_halves,project,
                           quantize_l1,snap_restore,two_atom_design)


def atom_pair(c,v):
    x=tuple(a-b for a,b in zip(c,v))
    y=tuple(a+b for a,b in zip(c,v))
    return {x:F(1)} if x==y else {x:F(1,2),y:F(1,2)}


def nonzero_pair(law):
    (a,b)=tuple(law)
    return tuple((u+v)/2 for u,v in zip(a,b)),tuple((v-u)/2 for u,v in zip(a,b))


def sup(x):
    return max(map(abs,x),default=F(0))


def diff(a,b):
    return tuple(x-y for x,y in zip(a,b))


def two_w_cost(p,q):
    p,q=tuple(p),tuple(q)
    if len(p)==1:
        return max(sup(diff(p[0],q0)) for q0 in q)
    if len(q)==1:
        return max(sup(diff(p0,q[0])) for p0 in p)
    return min(max(sup(diff(p[0],q[0])),sup(diff(p[1],q[1]))),
               max(sup(diff(p[0],q[1])),sup(diff(p[1],q[0]))))


def axis(law,d):
    return tuple(project(law,tuple(int(i==j) for i in range(d))) for j in range(d))


def exact_blocks():
    cases=0
    for d in range(2,10):
        c=tuple(F(i,3) for i in range(d))
        mags=tuple(F(1+(7*i)%d,3+i%3) for i in range(d))
        for s in product((-1,1),repeat=d-1):
            v=tuple(z*a for z,a in zip((1,)+s,mags))
            law=atom_pair(c,v)
            for r in (1,d-1) if d>2 else (1,):
                D=two_atom_design(axis(law,d),r)
                reads=[project(law,b.direction) for b in D.probes]
                assert D.decode(reads)==law
                cases+=1
    return cases


def noisy(table,e,rng):
    z=defaultdict(F)
    for x,p in table.items():
        for h in range(3):
            z[x+e*F(rng.randrange(-20,21),20)]+=p/3
    return dict(z)


def noisy_blocks():
    rng=Random(600)
    cases=0
    for d in (2,3,5,9,14,27):
        for _ in range(27):
            c=tuple(F(rng.randrange(-70,70),13) for i in range(d))
            v=tuple(F(rng.randrange(-10,11),17) for i in range(d))
            law=atom_pair(c,v)
            r=rng.randrange(1,d)
            e=F(1,rng.randrange(2,2000))
            obs=[noisy(t,e,rng) for t in axis(law,d)]
            D=two_atom_design(obs,r)
            ss=[noisy(project(law,b.direction),e,rng) for b in D.probes]
            pred=D.decode(ss)
            L=(d-1+r-1)//r
            assert two_w_cost(law,pred)<=(12*2**L+2)*e
            cases+=1
    return cases


def transport_one(a,b):
    xx=sorted(a)
    yy=sorted(b)
    aw=[a[u] for u in xx]
    bw=[b[u] for u in yy]
    i=j=0
    while i<len(xx) and j<len(yy):
        t=min(aw[i],bw[j])
        aw[i]-=t
        bw[j]-=t
        yield xx[i],yy[j],t
        if not aw[i]:
            i+=1
        if not bw[j]:
            j+=1
    assert not any(aw) or sum(aw)==0
    assert not any(bw) or sum(bw)==0


def quant_grid():
    rng=Random(123)
    quant_checks=grid_checks=0
    for n in range(2,10):
        for _ in range(7):
            x=list(dict.fromkeys(F(rng.randrange(-120,120),17) for _ in range(n+8)))[:n]
            raw=[rng.randrange(1,20) for i in range(n)]
            weights={v:F(w,sum(raw)) for v,w in zip(x,raw)}
            for q in range(1,n+1):
                support,cost=quantize_l1(weights,q)
                assert cost==sum(w*min(abs(v-y) for y in support) for v,w in weights.items())
                assert cost==min(sum(w*min(abs(v-y) for y in S) for v,w in weights.items())
                                for S in combinations(x,q))
                quant_checks+=1
    for d,q in ((2,2),(2,3),(2,4),(3,2),(3,3),(4,2)):
        for _ in range(8):
            xx=list(dict.fromkeys(tuple(F(rng.randrange(-10,11),7) for _ in range(d))
                                  for _ in range(q+5)))[:q]
            raw=[rng.randrange(1,30) for i in range(q)]
            law={v:F(w,sum(raw)) for v,w in zip(xx,raw)}
            e=F(1,57)
            tables=[noisy(t,e,rng) for t in axis(law,d)]
            landmarks=[quantize_l1(t,q)[0] for t in tables]
            grid=grid_from_marginals(tables,q,max_points=100)
            direction,margin=grid_probe(grid,rng)
            final=noisy(project(law,direction),e,rng)
            pred=snap_restore(final,grid,direction)
            shadow=defaultdict(F)
            move=F(0)
            for x,w in law.items():
                y=tuple(min(S,key=lambda z:abs(z-v)) for v,S in zip(x,landmarks))
                shadow[y]+=w
                move+=w*sup(diff(x,y))
            inv={dot(direction,x):x for x in grid}
            total=sum(w*sup(diff(inv[x],inv[y])) for x,y,w in
                      transport_one(project(pred,direction),project(shadow,direction)))
            assert move<=2*d*e
            assert move+total<=2*d*e+2*(e+2*d*e)/margin
            grid_checks+=1
    return quant_checks,grid_checks


def buckets():
    checks=0
    for d in (3,5,8,10):
        for r in (1,2,3):
            K=max(1,int(2**((d-2)/r)))
            def policy(path):
                key=sum((j+1)*v for j,v in enumerate(path))
                z=tuple(((i*i+3*i+7*key)%13)-6 for i in range(d))
                den=sum(map(abs,z))
                return tuple(F(a,den) for a in z) if den else (F(1),)+(F(0),)*(d-1)
            names=defaultdict(list)
            for tail in product((-1,1),repeat=d-1):
                x=(1,)+tail
                path=()
                for j in range(r):
                    a=abs(dot(x,policy(path)))
                    k=min(K-1,(a*K).numerator//(a*K).denominator)
                    val=F(2*k+1,2*K)
                    assert abs(a-val)<=F(1,2*K)
                    path+=(k,)
                names[path].append(x)
            assert len(names)<=K**r<=2**(d-2)
            for g in names.values():
                if len(g)>1:
                    assert two_w_cost(atom_pair((0,)*d,g[0]),atom_pair((0,)*d,g[1]))==2
            checks+=1
    for q in range(16,201):
        K=q*q//20
        assert comb(K+q-1,q)<factorial(q)
    return checks,185


if __name__=="__main__":
    a=exact_blocks()
    b=noisy_blocks()
    c=quant_grid()
    d=buckets()
    print("A123 PASS: exact two-atom cases=%d, noisy cases=%d; exact quantizers=%d,"
          " general-q grid fits=%d; rounded transcript controls=%d,"
          " permutation-count controls=%d" % ((a,b)+c+d))
