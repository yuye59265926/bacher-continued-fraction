"""Exact bounded replay for #530; import oscillatory_fit_barriers.py."""
from fractions import Fraction as Q
from random import Random
from oscillatory_fit_barriers import (demo_certificate, example_height,
                                      unit_arc, weight_vector)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def g(t,x,y):
    return (x-2)**2+(y-t)**2


def weighted(t,epsilon,p):
    x,y,z=p
    r=(x-2,y+1,y-1,z-1)
    w=weight_vector(t,epsilon)
    return dot(w,tuple(v*v for v in r))


def main():
    rng=Random(530)
    rational_points=0
    combos=0
    positive=0
    last_peak=None
    lows=[]
    for n in range(1,81):
        row=demo_certificate(n)
        lo,s,hi=row['arc']
        height=row['height']
        a=row['base']
        tau=row['parameter']
        mu,gap=row['radial_multiplier'],row['support_gap']
        assert a==(unit_arc(s))
        assert (2,tau)==tuple((1+mu)*x for x in a)
        assert all(example_height(t)==height for t in (lo,s,hi))
        assert gap>0 and row['peak_half_width']>0
        examples=[(1,0,0),(1,0,1),(-1,0,0)]
        ts=[lo,hi,s,s/7,2*s,s/2,3*s]+[s*Q(rng.randrange(-30,52),20) for _ in range(24)]
        ts=[z for z in ts if z]
        ts += [Q(i,11) for i in range(-12,13) if i]
        for r in ts:
            q=unit_arc(r)
            z=example_height(r)
            assert q[0]**2+q[1]**2==1 and 0<=z<=1
            if r<lo or r>hi:
                assert 1-dot(a,q)>=gap
            else:
                assert z==height
            examples.append((*q,z))
            rational_points+=1
        eps=row['trough_epsilon_upper']/2 if height==0 else Q(1,3)
        assert all(w>0 for w in weight_vector(tau,eps))
        assert min(weight_vector(tau,eps)[:3])>Q(1,5)
        reference=(*a,height)
        for j in range(16):
            ids=[rng.randrange(len(examples)) for _ in range(4)]
            xw=[Q(rng.randrange(1,30)) for _ in ids]
            total=sum(xw)
            q=tuple(dot(xw,col)/total for col in zip(*(examples[i] for i in ids)))
            xy,z=q[:2],q[2]
            eta=1-dot(a,xy)
            assert eta>=gap*(1-z if height else z)
            delta=g(tau,*xy)-g(tau,*a)
            assert delta==sum((x-y)**2 for x,y in zip(xy,a))+2*mu*eta
            assert weighted(tau,eps,q)-weighted(tau,eps,reference)==delta+eps*((z-1)**2-(height-1)**2)
            assert weighted(tau,eps,q)>=weighted(tau,eps,reference)
            if height==1 and z<=row['height_cut']:
                assert weighted(tau,eps,q)-weighted(tau,eps,reference)>=2*row['parameter_ceiling']*row['peak_half_width']
            if height==0 and z>0:
                assert weighted(tau,eps,q)-weighted(tau,eps,reference)>=2*(mu*gap-eps)*z>0
            combos+=1
        assert a[1]>0 and a[1]<2*s
        if height:
            if lows:
                assert 0<a[1]<lows[-1]
            last_peak=a[1]
        else:
            assert 0<a[1]<last_peak
            lows.append(a[1])
            positive+=1
    print('80 rational arc plateau certificates, low fits explicitly positive',positive)
    print('rational generator checks',rational_points,'weighted convex combinations',combos)
    print('odd/even barrier order reproduced down to index 80')


if __name__=='__main__':
    main()
