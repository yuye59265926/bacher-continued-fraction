"""Author replay for #605. Keep next to log_ray_tomography.py."""
from fractions import Fraction as F
from random import Random
from log_ray_tomography import (
    pack,dot,norm,project,wp_power,radial_law,angular_pair,mix_rays,
    signed_projection_moment,common_proxy,radial_power_bound,certificate,
    ray_distance_inf,first_moment_checksum,fixed_ray_power_balance,
)


def thin(R,m):
    return pack([(x,w*m) for x,w in R]+[(0,1-m)])


def scale(R,t):
    return pack((x*t,w) for x,w in R)


def moments(A,D):
    return tuple(sum(w*x[0]**i*x[1]**j for x,w in A)
                 for i in range(D+1) for j in range(D+1-i))


def main():
    rg=Random(6052026)
    gaps=0
    for p in range(1,13):
        for D in (p,p+3):
            V,W=angular_pair(p,3,D)
            assert moments(V,D)==moments(W,D)
            assert fixed_ray_power_balance(V,W,p)
            assert not fixed_ray_power_balance(V,[((1,0,0),F(1))],p)
            assert all(norm(x)==1 for A in [V,W] for x,w in A)
            for a in [V,W]:
                b=W if a is V else V
                for x,_ in a:
                    for y,_ in b:
                        assert ray_distance_inf(x,y)>=F(1,D+1)
                        gaps+=1
            for _ in range(27):
                raw=[rg.randint(-13,13) for _ in range(3)]
                row=tuple(F(z,max(1,sum(map(abs,raw)))) for z in raw)
                assert signed_projection_moment(V,row,p)==signed_projection_moment(W,row,p)
    dilate=0
    for p in range(1,8):
        for N in [4,16,33]:
            q=F(5,4)
            R=radial_law(p,q,N)
            assert sum(w*x**p for x,w in R)==1
            U=radial_power_bound(p,q,N)
            for t in [F(0),F(1),q**(-N-2)]+[F(j,17) for j in range(1,17)]:
                assert wp_power(scale(R,t),thin(R,t**p),p)<=U
                dilate+=1
            for k in [0,1,N//2,N,N+2]:
                t=q**(-k)
                aa=scale(R,t)
                bb=thin(R,t**p)
                A=dict(aa);B=dict(bb)
                from_cut=sum(max(F(0),w-B.get(x,F(0)))*x**p for x,w in aa)
                to_cut=sum(max(F(0),w-A.get(x,F(0)))*x**p for x,w in bb)
                assert from_cut==to_cut==F(min(k,N),N)*t**p
    oracles=0
    for p in range(1,9):
        for n in (3,5,7):
            (V,W),R,lower,U=certificate(p,n,degree=p+1)
            A=mix_rays(V,R)
            B=mix_rays(W,R)
            assert moments(A,p+1)==moments(B,p+1)
            assert all(sum(w*norm(x)**p for x,w in t)==1 for t in (A,B))
            assert 0<lower==F(1,p+2)
            for _ in range(7):
                raw=[rg.randint(-15,15) for _ in range(2)]
                a=tuple(F(x,max(1,sum(map(abs,raw)))) for x in raw)
                pA=project(A,a);pB=project(B,a)
                proxy=common_proxy(V,R,a,p)
                assert proxy==common_proxy(W,R,a,p)
                for P in [pA,pB]:
                    assert wp_power(P,proxy,p)<=U/(2**p)
                assert wp_power(pA,pB,p)<=U
                mid=pack([(x,w/2) for x,w in pA+pB])
                for P in [pA,pB]:
                    assert wp_power(P,mid,p)<=U/2
                oracles+=1
    checks=0
    for N in range(1,46):
        A,B,D,L=first_moment_checksum(N)
        assert [sum(w*norm(x) for x,w in T) for T in (A,B)]==[1,F(1,2)]
        assert project(A,(1,0))==project(B,(1,0))
        assert project(A,(0,1))==project(B,(0,1))
        P=project(A,(F(1,2),F(1,2)))
        Q=project(B,(F(1,2),F(1,2)))
        assert wp_power(P,Q,1)==D
        assert L==F(1,2)+D
        assert wp_power(project(A,(F(1,2),F(-1,2))),project(B,(F(1,2),F(-1,2))),1)==F(1,2)
        checks+=1
    print(f"{gaps} angular separations; {24*27} signed moment checks + mixed tensors; "
          f"{dilate} radial dilation checks and {7*3*5} exact overlaps; "
          f"{oracles} all-order proxy/midpoint checks; {checks} exact checksum endpoints")


if __name__=="__main__":
    main()
