"""Author exact replay; imports row_stable_direction.py and A49 metric_trust_bracket.py."""
from fractions import Fraction as Q
from random import Random
from row_stable_direction import stable_direction
from metric_trust_bracket import bracket


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def check_rows(A,d,h):
    if not isinstance(h,(list,tuple)):
        h=[h]*len(A)
    cert=stable_direction(A,d,h)
    e=cert['direction']
    v=[dot(row,e) for row in A]
    q=[dot(row,d) for row in A]
    diff=[x-y for x,y in zip(d,e)]
    if cert['projection_indices']:
        B=[A[i] for i in cert['projection_indices']]
        assert diff==[dot(col,cert['projection_coefficients']) for col in zip(*B)]
    else:
        assert not any(diff)
    assert cert['projection_error_sq']==dot(diff,diff)
    assert [i for i,z in enumerate(v) if z==0]==list(cert['zero_rows'])
    for i,y in enumerate(v):
        if y:
            assert y*(q[i]-h[i])>0 and y*(q[i]+h[i])>0
    return len(cert['cleanup_rounds'])


def main():
    rng=Random(527)
    rounds=[0]*9
    for _ in range(200):
        n=rng.randrange(1,7)
        m=rng.randrange(1,12)
        A=[[rng.randrange(-7,8) for _ in range(n)] for _ in range(m)]
        d=[Q(rng.randrange(-3,4),rng.randrange(1,18)) for _ in range(n)]
        tol=[Q(rng.randrange(0,9),11) for _ in range(m)]
        rounds[check_rows(A,d,tol)]+=1
    for n in range(2,8):
        # Force a new sign failure on each cleanup round (bidiagonal chain).
        # Wiping coordinate i of d makes the next row's sign reverse.
        # Using growing d_j and positive multipliers makes initial row values
        # positive and each not initially within the small noise interval.
        A=[[int(i==0) for i in range(n)]]
        d=[Q((-1)**i) for i in range(n)]
        for i in range(1,n):
            row=[0]*n
            row[i-1]=3
            row[i]=1
            A.append(row)
        assert check_rows(A,d,1)==n

    # A fixed shifted unit circle, 4 fixed response rows, 2 nearby samples.
    # Check exact KKT of both samples, then enclose the actual mixed solution.
    sharp=0
    for j in range(6,37):
        t=Q(1,2**j)
        x,y=2*t*t/(1+t*t),2*t/(1+t*t)
        a1=x/2
        la=(x-a1)/(1-x)
        eta=la*y/(Q(1,2)-y)
        assert (x-1)**2+y*y==1
        assert la>0 and eta>0
        assert (x-a1+la*(x-1),eta*(y-Q(1,2))+la*y)==(0,0)
        w1=(1-a1,a1,3*eta/4,eta/4)
        w2=(1-t,t,eta/2,eta/2)
        assert all(z>0 for z in w1+w2)
        assert (t-1)**2<1
        assert x*x+y*y<=9*t*t
        a=(t+a1)/2
        z2=2*a-a*a
        assert t/2<=z2<Q(1,16)
        # Interior point of the circle cannot be supplied as mixed witness;
        # use an independent exact multiplier bracketing oracle from #526.
        H=((1,0),(0,eta))
        c=(a-1,eta/4)
        f=bracket(H,c,1,metric_tol_sq=t*t/10**4)
        u,v=f['point']
        assert u*u+v*v<=1 and f['metric_error_sq']<=t*t/10**4
        assert v>0 and v*v>=t/4
        # v - t/100 >= v/2 for these t, so true vertical displacement >=sqrt(t)/4.
        assert v>=t/50
        sharp+=1

    # Non-strict perspective body: exact positive weights and KKT on the
    # smooth perspective part, with a normal at y=0. Averaged first row
    # coefficients are symmetric and jointly optimized at (0,0,1).
    curved=0
    for j in range(3,33):
        t=Q(1,2**j)
        la=1+t*t
        a=(2+t*t)*t
        b=la*t*t/2
        w=(1+a,1-a,1,b)
        w_alt=(w[1],w[0],w[2],w[3])
        assert all(z>0 for z in w+w_alt)
        assert t*t==t*t*(1-0)
        g=(w[0]*(t-1)+w[1]*(t+1),w[2]*(t*t+1),-w[3])
        assert tuple(x+la*y+b*z for x,y,z in zip(g,(2*t,-1,t*t),(0,0,-1)))==(0,0,0)
        assert tuple((x+y)/2 for x,y in zip(w,w_alt))==(1,1,1,b)
        assert t*t+t**4<4*t*t
        curved+=1
    print('200 random row certificates, cleanup depth counts',rounds)
    print('6 forced multi-step row purges')
    print('fixed-circle sharp rational profiles',sharp,'perspective paired discontinuity profiles',curved)


if __name__=='__main__':
    main()
