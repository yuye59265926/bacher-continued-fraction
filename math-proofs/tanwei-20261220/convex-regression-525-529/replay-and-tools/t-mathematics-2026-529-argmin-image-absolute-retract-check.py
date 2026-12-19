"""Exact author replay; requires minimizer_isolation_certificate.py."""
from fractions import Fraction as Q
from random import Random
from minimizer_isolation_certificate import demo, isolation_certificate, shift_bound


def outside_min(obj,opt,anchor,r):
    options=[]
    for l,u in [(-1,min(1,anchor-r)),(max(-1,anchor+r),1)]:
        if l<=u:
            options.append(obj(min(u,max(l,opt))))
    return None if not options else min(options)-obj(anchor)


def circle_f(u,s):
    return ((s-u)**2
            + max(0,1-2*u)/u*max(0,u-s)
            + max(0,2*u-1)/(1-u)*max(0,s-u))


def circle_mix_min(us,w):
    nodes=sorted(set([Q(0),Q(1)]+list(us)))
    def derivative_terms(u,s,side):
        a,b=max(0,1-2*u)/u,max(0,2*u-1)/(1-u)
        flag=s>u or (s==u and side=='+')
        return 2*(s-u)+(b if flag else -a)
    def derivative(s,side):
        return sum(v*derivative_terms(u,s,side) for u,v in zip(us,w))
    ans=set()
    for s in nodes[1:-1]:
        if derivative(s,'-')<=0<=derivative(s,'+'):
            ans.add(s)
    for l,r in zip(nodes,nodes[1:]):
        s=(l+r)/2
        x=s-derivative(s,'+')/(2*sum(w))
        if l<x<r:
            ans.add(x)
    assert len(ans)==1
    return ans.pop()


def main():
    rng=Random(529)
    d=demo()
    mix=isolation_certificate(**d)
    assert mix['certified'] and mix['margin']>0
    one=dict(d,weights=[1,0])
    two=dict(d,weights=[0,1])
    assert not isolation_certificate(**one)['certified']
    assert not isolation_certificate(**two)['certified']
    assert shift_bound(mix,Q(1,500))['certified']

    pts=[(Q(i,100),) for i in range(-100,101)]
    count=shifts=0
    for _ in range(150):
        cs=[Q(rng.randrange(-40,41),20) for _ in range(rng.randrange(1,8))]
        w=[Q(rng.randrange(0,25),17) for _ in cs]
        if not any(w): w[0]=Q(1)
        p=Q(rng.randrange(-99,100),100)
        r=Q(rng.randrange(1,241),100)
        got=isolation_certificate(pts,[[(x-c)**2 for c in cs] for (x,) in pts],
                                  [p],[(p-c)**2 for c in cs],
                                  [2*(1+abs(c)) for c in cs],
                                  w,Q(1,200),r)
        def F(x): return sum(a*(x-c)**2 for a,c in zip(w,cs))
        opt=sum(a*c for a,c in zip(w,cs))/sum(w)
        exact=outside_min(F,opt,p,r)
        if exact is not None:
            assert got['margin'] is not None and got['margin']<=exact
            assert not got['certified'] or exact>0
            count+=1
        else:
            assert got['vacuous'] or got['checked_points']>0
        p2=min(1,max(-1,p+Q(rng.randrange(-16,17),100)))
        shifted=shift_bound(got,abs(p-p2))
        exact2=outside_min(F,opt,p2,shifted['target_radius'])
        if exact2 is not None:
            assert shifted['margin'] is not None and shifted['margin']<=exact2
            shifts+=1

    for _ in range(100):
        us=[Q(rng.randrange(1,79),80) for _ in range(rng.randrange(1,12))]
        ws=[Q(rng.randrange(1,37),37) for _ in us]
        assert all(circle_f(u,0)==circle_f(u,1) and circle_f(u,u)==0 for u in us)
        h=circle_mix_min(us,ws)
        assert 0<h<1
        f=lambda s:sum(w*circle_f(u,s) for u,w in zip(us,ws))
        assert f(h)<f(0)==f(1)
        for s in [Q(0),Q(1),Q(1,2),*us]:
            assert f(s)>=f(h)
    print('joint isolation with both singleton certificates failing')
    print('150 objective tables; nonvacuous exact margin checks',count,'anchor shifts',shifts)
    print('100 exact convex mixtures on the punctured-circle model')


if __name__=='__main__':
    main()
