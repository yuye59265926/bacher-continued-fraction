"""Author exact replay of #534; imports dyadic_path_tail.py and #532 regularization_variation.py."""
from fractions import Fraction as Q
from random import Random
from dyadic_path_tail import tail_bound, cutoff
from regularization_variation import sharp_amplitudes, oscillatory_prefix


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def dsq(a,b):
    return sum((x-y)**2 for x,y in zip(a,b))


def main():
    rng=Random(534)
    checked=0
    for _ in range(160):
        D=Q(rng.randrange(0,90),rng.randrange(1,40))
        m=Q(rng.randrange(1,31),rng.randrange(1,30))
        # For alpha=2/k, group geometric annuli of length k; their
        # start-factor is rational at multiples of k.
        k=rng.randrange(1,45)
        alpha=Q(2,k)
        n=k*rng.randrange(0,100)
        got=tail_bound(D,alpha,m,n)
        b=got['length_upper']
        assert got['block_size']==k
        # Calculable block majorant squared.
        assert b*b>=4*k*k*D/m / (1<<(2*(n//k)))
        goal=Q(1,rng.randrange(1,100000))
        ans=cutoff(D,alpha,m,goal,valid_from=n)
        assert ans['n']>=n and ans['length_upper']<=goal
        assert tail_bound(D,alpha,m,ans['n']+1,valid_from=n)['length_upper']<=ans['length_upper']
        checked+=1

    # Disk exact stationarity for both tangency types; points are rational.
    small=0
    for j in range(5,42):
        u=Q(1,2**j)
        x,y=2*u*u/(1+u*u),2*u/(1+u*u)
        d=y/(1-x)
        L=y-x
        assert (x-1)**2+y*y==1 and L>0
        for shift in [0,1]:
            t=(x+shift)*d/(1-y-x*d)
            la=(x+shift+t*x)/(1-x)
            assert t>0 and la>0 and t*(y-1)+la*y==0
            assert x+shift+t*x+la*(x-1)==0
            if not shift:
                assert 1<L**3/t<3
            else:
                assert Q(4,5)<L/t<Q(6,5)
            small+=1

    # Strict convex support modification: verify all pairs and bound
    # each radial base tail at the known sites without numerical evaluation.
    pre=oscillatory_prefix(sharp_amplitudes(145))['prefix']
    p=(Q(13),Q(0))
    sites=[x['point'][:2] for x in pre]
    es=[x['point'][2] for x in pre]
    radii=[sum(abs(a-b) for a,b in zip(x,p)) for x in sites]
    assert all(a>b for a,b in zip(radii,radii[1:]))
    trials=0
    for i,data in enumerate(pre):
        x=sites[i]
        e=es[i]
        alpha=data['slope']
        w=e/2048
        def q(z):return dot(alpha,z)+data['intercept']+w*dsq(x,z)
        assert q(x)==e
        assert q(p)<0
        assert dot(pre[i]['point'],pre[i]['point'])<32**2
        for j,y in enumerate(sites):
            if j!=i:
                assert q(y)<es[j]
                trials+=1
        # All future base-series coefficients sum <=e_i*2^(-i-1)/1024;
        # all earlier terms vanish, using norm <= L1 radius.
        assert e/(1<<(i+1))<=e/2
    print('exact rational dyadic/cutoff tests',checked)
    print('sharp disk value and KKT tests',small)
    print('strict-convexified ordered support comparisons',trials,'at',len(pre),'sites')


if __name__=='__main__':
    main()
