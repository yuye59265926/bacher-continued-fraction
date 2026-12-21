"""Cold replay #890. Only same-directory A413 dependency."""
from pathlib import Path
from runpy import run_path
from fractions import Fraction as F
from math import sqrt
import random

T=run_path(str(Path(__file__).with_name("t-tool-2026-critical-star-crossover.py")))

def cone_check():
    rng=random.Random(890); ntest=0
    for m,n in [(3,3),(3,5),(4,4),(4,8),(8,9),(14,12)]:
        q=2-F(2,min(m,n))
        for _ in range(20):
            mass=F(rng.randint(1,99),100)
            u=[mass/m]*m+[(1-mass)/n]*n
            raw=[F(rng.randint(1,99)) for j in u]
            nu=[x/sum(raw) for x in raw]
            # Orthogonal regular simplexes in a genuine Hilbert space.
            V=sum(F(k,k-1)*sum(x*x for x in z)-sum(z)**2/(k-1)
                  for k,z in ((m,nu[:m]),(n,nu[m:])))
            assert T['cone_capacity'](q,u,nu)>=q*V
            ntest+=1
        u=[F(1,m)]*m; raw=[F(rng.randint(0,29)) for j in u]
        nu=[x/sum(raw) for x in raw];q=2-F(2,m)
        V=F(m,m-1)*sum(x*x for x in nu)-F(1,m-1)
        assert T['cone_capacity'](q,u,nu)==q*V
    print(ntest,"rational two-simplex cones and six equality cases")

def tilt_check():
    n=0
    for B,A in [(F(1,4),F(7,8)),(F(3,2),F(1,4)),(F(2),F(0)),(F(9,2),-F(3,2)),(F(8),-F(4))]:
        M=A+B
        p0=max(F(0),-A/B)
        for i in range(101):
            p=F(i,100); g=max(F(0),A+B*p)
            w=max(p,p0); G=(1-w)*(A+B*(1+w)/2)
            assert 2*B*G>=g*(M-g)
            if p>=p0:
                assert 2*B*G-g*(M-g)==B*M*(1-p)
            else:
                assert 2*B*G-g*(M-g)==2*B
            n+=1
    print(n,"exact occupation-tilt pointwise identities in both regimes")

def main():
    cone_check()
    tilt_check()
    K=T['K']; C=T['coefficient']; th=T['theta']
    assert abs(C(0,1)-sqrt(K*(.5+1/sqrt(3))))<1.e-13
    over=0
    for gamma,rho in [(-2,1.),(-.5,.7),(0,1.),(.5,1.6),(2,1.),(4,.5)]:
        bnd=T['critical_window'](gamma,rho)
        assert abs(th(bnd,rho)-gamma)<2.e-13
        A,B,p0=T['tilt_params'](gamma,rho)
        over+=p0>0
        s=2*B; Nint=4000
        vals=[(T['tilt_tail']((i+.5)/Nint,A,B)[0],(i+.5)/Nint) for i in range(Nint)]
        assert abs(sum(g for g,p in vals)/Nint-1)<2.e-7
        d=sum(s*g*p-g*g for g,p in vals)/Nint
        assert abs(C(gamma,rho)*d-gamma)<2.e-7
        arr=[T['uniform_demo'](n,gamma,rho) for n in (4096,65536,1048576)]
        assert all(x[1]<0 and x[0]>=x[3]-1.e-8 for x in arr)
        assert arr[0][0]>arr[1][0]>arr[2][0] and arr[2][0]-arr[2][3]<.08
        N=262144;h=N**(-.5);b=sqrt(2+gamma*h)-1
        for fac in (.96,1.04):
            m=int(bnd*fac*rho/h+.5)
            logs=[(i+.5)/(rho*N) for i in range(m)]
            gap,w,P=T['prefix_external'](logs,b)
            assert (gap>0)==(fac>1) and abs(sum(w)-1)<1.e-11
            a=[__import__('math').exp(y) for y in logs]
            u=[x*y for x,y in zip(w,a)]; S=sum(u)
            H=S*S-2*b*S-b*b-2*sum(x*x for x in u)
            # Direct exact-form power derivative versus reconstructed stationary value.
            assert abs(H-gap)<1.e-10
            gr=[2*x*(S-b)-4*r*x for x,r in zip(a,u)]
            ref=max(gr)
            assert all(abs(z-ref)<1.e-9 for z,p in zip(gr,w) if p>1.e-10)
        print("gamma/rho",gamma,rho,"benchmark",C(gamma,rho),"finite",arr[-1])
    assert over>=2
    print("18 real Euclidean prefixes and 12 opposite power signs; numerical arithmetic only")

if __name__=="__main__":main()
