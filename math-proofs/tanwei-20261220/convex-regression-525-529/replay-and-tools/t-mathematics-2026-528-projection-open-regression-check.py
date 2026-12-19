"""Exact author checks for #528; import duplicate_row_scalarization.py."""
from fractions import Fraction as Q
from random import Random
from duplicate_row_scalarization import model, encode, decode, mix


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def norm2(x):
    return dot(x,x)


def check(A,I,centers,totals,x):
    m=model(A,I)
    w=encode(I,centers,totals)
    got=decode(I,w)
    assert all(z>0 for z in w)
    assert got['totals']==tuple(totals) and got['centers']==tuple(centers)
    original=sum(t*(dot(a,x)-z)**2 for a,z,t in zip(m['expanded_matrix'],m['responses'],w))
    effective=sum(t*(dot(a,x)-z)**2 for a,z,t in zip(A,centers,totals))
    assert original==effective+got['objective_constant']
    return w


def main():
    rng=Random(528)
    for _ in range(160):
        n=rng.randrange(1,8)
        m=rng.randrange(1,10)
        A=[[Q(rng.randrange(-5,6),rng.randrange(1,11)) for _ in range(n)] for _ in range(m)]
        x=tuple(Q(rng.randrange(-8,9),rng.randrange(1,10)) for _ in range(n))
        l=[Q(rng.randrange(-21,21),11) for _ in range(m)]
        u=[z+Q(rng.randrange(3,51),13) for z in l]
        I=list(zip(l,u))
        c=[[a+(b-a)*Q(rng.randrange(1,30),30) for a,b in I] for _ in range(2)]
        h=[[Q(rng.randrange(1,50),rng.randrange(1,17)) for _ in I] for _ in range(2)]
        wa,wb=[check(A,I,j,k,x) for j,k in zip(c,h)]
        s=Q(rng.randrange(33),32)
        w=mix(wa,wb,s)
        d=decode(I,w)
        ta=d['totals']
        assert ta==tuple(s*a+(1-s)*b for a,b in zip(*h))
        assert d['centers']==tuple((s*a*x0+(1-s)*b*y0)/t
                                   for a,b,x0,y0,t in zip(*h,*c,ta))
        sum_q=sum(w0*(dot(a,x)-b)**2 for a,b,w0 in zip(
             model(A,I)['expanded_matrix'],model(A,I)['responses'],w))
        assert sum_q==sum(w0*(dot(a,x)-b)**2 for a,b,w0 in zip(
             A,d['centers'],ta))+d['objective_constant']

    # One fixed cone, one fixed 10-row duplicated regression. Compute
    # exact objective comparison certificates, not any optimizer by sampling.
    L=((1,0,0),(0,1,0))
    eye=((1,0,0),(0,1,0),(0,0,1))
    A=L+eye
    I=((-1,1),)*2+((-1,2),)*3
    q=(0,0,0)
    p=(0,0,1)
    model0=model(A,I)
    paired=0
    for j in range(3,40):
        t=Q(1,2**j)
        u,v=2*t*t/(1+t*t),2*t/(1+t*t)
        eps=t**8
        pt=(u,v,1)
        assert norm2(pt)==1+2*u
        assert (u-1)**2+v*v==1 and u>0
        w1=check(A,I,(u,v)+q,(1,1)+(eps,)*3,pt)
        w2=check(A,I,(0,0)+p,(1,1)+(eps**2,)*3,p)
        assert model(A,I)==model0
        error=2*t**4
        assert eps*norm2(pt)<=error**2 and u-error>0
        # For any fitted primary projection within error of (u,v), cone
        # gives z >= (u - 2*t*error)/(u+error). All terms exact.
        assert norm2((u,v))<=4*t*t
        assert (u-2*t*error)/(u+error)>=1-3*t*t
        half=mix(w1,w2)
        data=decode(I,half)
        assert data['centers'][:2]==(u/2,v/2)
        assert data['totals'][:2]==(1,1)
        mr=tuple(x/2 for x in pt)
        assert (norm2(mr)+eps*norm2(tuple(a-b for a,b in zip(mr,p))))<Q(9,25)
        # Recompute the effective mixing coefficient if both weights are
        # normalized first. Same half-gap property within the exact bound.
        wa,wb=sum(w1),sum(w2)
        theta=wb/(wa+wb)
        norm_a=tuple(w/wa for w in w1)
        norm_b=tuple(w/wb for w in w2)
        norm_mix=mix(norm_a,norm_b)
        assert sum(norm_mix)==1
        d=decode(I,norm_mix)
        assert d['centers'][:2]==(theta*u,theta*v)
        zr=tuple(theta*x for x in pt)
        factor=(1-theta)*eps/theta
        assert norm2(zr)+factor*norm2(tuple(a-b for a,b in zip(zr,p)))<Q(9,25)
        paired+=1

    # In a contrasting product of a disk with [0,1], projection (x,z)
    # has interval fibers at tangency, and these shrink to the correct point.
    for i in range(1,21):
        t=Q(1,2**i)
        x,y=(1-t*t)/(1+t*t),2*t/(1+t*t)
        assert x*x+y*y==1 and y>0 and y*y<4*t*t
        assert (1-x)*(1+x)==y*y
    for kind in range(4):
        inputs=[
          (((0,1),),(1,),(1,)),
          (((0,0),),(0,),(1,)),
          (((0,1),),(Q(1,2),),(0,)),
          (((0,1),),(Q(1,2),Q(1,2)),(1,))]
        try: encode(*inputs[kind])
        except ValueError: pass
        else: raise AssertionError('accepted malformed input')
    print('160 exact two-model averages and 320 direct objective identities')
    print('fixed bad projection scales',paired,'raw and normalized')
    print('20 open cylinder fiber scales; 4 invalid-input checks')


if __name__=='__main__':
    main()
