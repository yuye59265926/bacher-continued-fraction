"""Author replay for A307. Standard library; adjacent tool only."""
from pathlib import Path
import random
import runpy

if "ring_data" not in globals():
    api=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-dark-ring-covariogram.py")))
    for k in ("bessel","dark_ring","disk_fourier","samples","intensities","jets",
              "recover_jets","ring_data","match_light_baseline"):
        globals()[k]=api[k]


def scale(x,t):
    return [t*v for v in x]


def err(a,b):
    return max(abs(x-y) for x,y in zip(a,b))


def main():
    r=dark_ring()
    assert abs(r-3.8317059702075125)<3e-14
    assert abs(bessel(1,r))<1e-14
    for k in range(2,70):
        assert bessel(k,r)>0 and bessel(k,1)>0
    angles=samples(19)
    z=[0.]*9
    for t in (1.,r,3.5):
        assert err(intensities(z,z,t,angles),[disk_fourier(t)**2]*len(angles))<1e-12

    rg=random.Random(784)
    for N in (3,4,5,6,7):
        for repeat in range(4):
            c=[rg.uniform(-2,2)*0.3 for _ in range(N+1)]
            s=[rg.uniform(-2,2)*0.3 for _ in range(N+1)]
            c[1]=s[0]=s[1]=0.
            low,high=jets(c,s)
            C,S,R=recover_jets(N,low,high,tol=1e-9)
            expected1=c+s
            expected2=[(-1)**n*x for n,x in enumerate(c)]+[
                       (-1)**n*x for n,x in enumerate(s)]
            assert min(err(C+S,expected1),err(C+S,expected2))<2e-8, (N,C,S,c,s,R)
            assert R<2e-8, (N,R)

    c=[.25,0,.31,-.18,0,.27]
    s=[0,0,-.14,.13,.11,-.19]
    D1,D2=jets(c,s)
    g=[-.2,0,.19,.1,-.23,.17]; h=[0,0,.13,-.08,.2,.12]
    for acc in (0,1):
        errors=[]
        for eps in (.002,.001,.0005):
            x=[eps*a+acc*eps**2*b for a,b in zip(c,g)]
            y=[eps*a+acc*eps**2*b for a,b in zip(s,h)]
            low,high=ring_data(x,y)
            errors.append((err([(v-disk_fourier(1)**2)/eps for v in low],D1),
                           err([v/eps**2 for v in high],D2)))
        for i in (0,1):
            assert errors[-1][i]<errors[0][i]*.3,errors

    # Actual translated and reflected bodies, independent of the jet map.
    e=.008
    x=scale(c,e);y=scale(s,e)
    P,Q=ring_data(x,y)
    xp=x[:];yp=y[:];xp[1]=.13;yp[1]=-.06
    R,S=ring_data(xp,yp)
    assert err(P,R)<2e-13 and err(Q,S)<2e-15
    R,S=ring_data([(-1)**i*a for i,a in enumerate(x)],
                  [(-1)**i*a for i,a in enumerate(y)])
    assert err(P,R)<2e-13 and err(Q,S)<2e-15

    # Low measured ring exactly matched to numerical precision by a nontrivial
    # pure-odd seed plus its compensating even response.
    o=[0,0,0,.002,0,.002];s=[0.]*6
    f,g=match_light_baseline(o,s)
    A,B=ring_data(f,g)
    assert err(A,[disk_fourier(1)**2]*len(A))<1e-12
    assert max(B)>1e-8
    # True partial parity reversal is distinguishable.
    f2,g2=match_light_baseline([0,0,0,.002,0,-.002],s)
    A2,B2=ring_data(f2,g2)
    assert err(A,A2)<2e-12 and err(B,B2)>1e-8
    print("PASS: 20 finite jet inverses; two actual support path accelerations; "
          "disk, Bessel range and exact ambiguities; two light-compensated "
          "shapes separated on the dark ring (numerical quadrature).")


if __name__=="__main__":
    main()
