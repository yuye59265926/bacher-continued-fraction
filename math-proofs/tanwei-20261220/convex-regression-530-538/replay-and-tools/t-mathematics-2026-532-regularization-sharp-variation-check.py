"""Exact author replay for #532, with regularization_variation.py beside it."""
from fractions import Fraction as Q
from random import Random
from regularization_variation import energy_budget, sharp_amplitudes, oscillatory_prefix


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def sq(a):
    return dot(a,a)


def dsq(a,b):
    return sq(tuple(x-y for x,y in zip(a,b)))


def affine(row,x):
    return dot(row['slope'],x)+row['intercept']


def F(t,z):
    return (1+t)*(1+z[2])**2/2+t*sq(z[:2])/2


def G(z):
    return (sq(z[:2])+(1+z[2])**2)/2


def main():
    rng=Random(532)
    amps=sharp_amplitudes(180)
    tools=oscillatory_prefix(amps)
    P=tools['prefix']
    compared=0
    # Each rational affine row gives a genuine, strictly touching
    # support of the finite epigraph prefix, not just a value oracle.
    for i,a in enumerate(P):
        p=a['point']
        assert affine(a,p[:2])==p[2]>0
        assert all(affine(b,p[:2])<p[2] for j,b in enumerate(P) if i!=j)
        assert 0<a['t'] and a['weights']==(a['t'],a['t'],1+a['t'])
        assert a['t']/(1+a['t'])==(1+p[2])*a['lambda']
        assert 0<=p[0]<=14 and abs(p[1])<=1 and p[2]<=128
        compared+=len(P)-1
    rises=0
    for a,b in zip(P,P[1:]):
        p,q=a['point'],b['point']
        assert p[1]*q[1]<0 and b['t']<a['t']
        assert dsq(p,q)>=(abs(p[1])+abs(q[1]))**2
        rises+=1

    # Exact best-point checks at random rational projected points in the
    # same fixed polytope, as well as the strong supporting bound.
    queries=[]
    for _ in range(27):
        y=(Q(rng.randrange(0,281),20),Q(rng.randrange(-20,21),20))
        h=max([Q(0)]+[affine(a,y) for a in P])
        assert h<128
        queries.append((*y,h))
    trials=0
    for i in range(0,len(P),3):
        a=P[i]
        t,z=a['t'],a['point']
        for y in queries:
            assert F(t,y)-F(t,z)>=t*dsq(y,z)/2
            trials+=1

    rev=P[::-1]
    path=energy_budget([a['t'] for a in rev],[a['point'] for a in rev],
                       [G(a['point']) for a in rev],1)
    assert path['passes'] and path['weighted_sum']<=path['bound']

    # Exact one-dimensional saturating control F=-x, G=x^2/2,
    # x(t)=1/t for t>=1. Every weighted budget edge has equality.
    ts=[Q(1<<i) for i in range(65)]
    ys=[(1/t,) for t in ts]
    score=energy_budget(ts,ys,[sq(x)/2 for x in ys],1)
    assert score['passes'] and score['weighted_sum']==score['bound']
    assert all(a==b for a,b in score['contributions'])
    no=energy_budget([1,2],[(0,),(5,)],[1,0],1)
    assert not no['passes'] and no['defect_edges']==(0,)
    print('prefix positions',len(P),'strict pair supports',compared,'alternating edges',rises)
    print('finite-polytope rational comparison tests',trials)
    print('weighted energy budget valid; one-dimensional equalities',len(ts)-1,'and one rejection')


if __name__=='__main__':
    main()
