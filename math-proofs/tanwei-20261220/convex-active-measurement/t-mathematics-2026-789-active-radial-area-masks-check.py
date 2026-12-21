"""Cold author replay #789/A312. Standard library; place beside the tool."""
from pathlib import Path
from math import cos,sin,pi
import runpy
from random import Random

if "localized_witness" not in globals():
    globals().update({k:v for k,v in runpy.run_path(str(Path(__file__).with_name(
        "t-tool-2026-active-radial-area-masks.py"))).items()
        if not k.startswith("__")})


def independent_area(f,g,Q=149):
    Y=0.
    for k in range(Q):
        a=2*pi*k/Q
        h=1+sum(float(c)*cos(n*a)+float(s)*sin(n*a) for n,(c,s) in f.items())
        h+=sum(float(c)*cos(n*a)+float(s)*sin(n*a) for n,(c,s) in g.items())
        Y+=h*h/(2*Q)
    return Y


def independent_support_area(f,g,Q=149):
    Y=0.
    for k in range(Q):
        a=2*pi*k/Q
        h=2.
        hpp=0.
        for v in (f,g):
            for n,(c,s) in v.items():
                summand=float(c)*cos(n*a)+float(s)*sin(n*a)
                h+=summand
                hpp-=n*n*summand
        Y+=h*(h+hpp)/(2*Q)
    return Y


def minkowski_run():
    eta=F(1,32)
    R=Random(7809)
    bodies=0
    for _ in range(12):
        f={n:(F(R.randrange(-4,5),3000*n*n),F(R.randrange(-4,5),3000*n*n)) for n in range(2,11)}
        f[0]=(F(R.randrange(-4,5),3000),F(0))
        Y=minkowski_normalized_area(f)
        for n in tuple(f):
            for sine in ((False,True) if n else (False,)):
                u=cosine_or_sine_mask(n,eta,sine)
                T=minkowski_normalized_area(f,u)
                assert abs(independent_support_area(f,u)-float(T))<8e-15
                assert minkowski_to_coefficient(Y,T,n,eta,sine)==f[n][int(sine)]
        bodies+=1
    pairs=0
    for S in (5,6,9):
        for N in (2,3,5,8,16,31):
            w=minkowski_localized_witness(N,S)
            f,h=w["f"],w["negative"]
            assert minkowski_normalized_area(f)==minkowski_normalized_area(h)
            assert w["sup_separation"]==2*derivative_bounds(f)[0]>0
            for _ in range(9):
                u={n:(F(R.randrange(-13,14)),F(R.randrange(-13,14)))
                    for n in range(2*N-1,6*N+2)}
                z=max(derivative_bounds(u))
                u={n:(a*eta/z,b*eta/z) for n,(a,b) in u.items()}
                A,B=minkowski_normalized_area(f,u),minkowski_normalized_area(h,u)
                assert abs(A-B)<=w["area_gap_all_masks"]
                assert abs(A*A-B*B)<=w["intensity_gap_all_masks"]
                assert abs(A-B)==2*abs(inner(f,bending_mask(u)))
                pairs+=1
    nulls=0
    for M in range(1,9):
        modes=range(2*M+2,6*M+4,2)
        us=[]
        for _ in range(M):
            u={n:(F(R.randrange(-5,6)),F(R.randrange(-5,6))) for n in modes}
            z=max(derivative_bounds(u))
            us.append({n:(a*eta/z,b*eta/z) for n,(a,b) in u.items()})
        f=exact_minkowski_mask_null(us,first=2*M+2,stop=6*M+2)
        assert f and all(inner(f,bending_mask(g))==0 for g in us)
        assert all(minkowski_normalized_area(f,g)==minkowski_normalized_area(negate(f),g)
                   for g in us)
        nulls+=1
    for n in (2,4,10,40):
        f={n:(F(1,10**7),F(0))}
        u=cosine_or_sine_mask(n,eta)
        A=minkowski_normalized_area(f,u)-minkowski_normalized_area(negate(f),u)
        B=normalized_area(f,u)-normalized_area(negate(f),u)
        assert A/B==1-n*n  # exact mechanism contrast, not an asymptotic claim
    print(f"PASS Minkowski: {bodies} exact support reconstructions, {pairs} "
          f"all-mask witness checks, {nulls} finite query nulls, and 4 exact "
          "cross-model attenuation contrasts.")


def run():
    eta=F(1,32)
    rng=Random(789)
    profiles=0
    for _ in range(18):
        f={n:(F(rng.randrange(-4,5),3000*n*n),F(rng.randrange(-4,5),3000*n*n))
           for n in range(0,11) if n}
        f[0]=(F(rng.randrange(-4,5),3000),F(0))
        Y=normalized_area(f)
        assert abs(independent_area(f,{})-float(Y))<3e-15
        measurements=[]
        for n in range(11):
            for sine in ((False,True) if n else (False,)):
                g=cosine_or_sine_mask(n,eta,sine)
                Z=normalized_area(f,g)
                assert abs(independent_area(f,g)-float(Z))<3e-15
                assert origin_intensity(f,g)==Z*Z
                measurements.append((n,sine,eta,Z))
        assert solve_area_profile(Y,measurements)==profile(f)
        profiles+=1
    wtests=0
    for S in (5,6,9):
        for N in (2,3,5,8,16,31):
            w=localized_witness(N,S)
            f,h=w["f"],w["negative"]
            assert all(n%2==0 and 2*N<n<6*N for n in f)
            assert normalized_area(f)==normalized_area(h)
            assert w["sup_separation"]==2*derivative_bounds(f)[0]
            assert w["L2_separation_squared"]==4*inner(f,f)>0
            for _ in range(9):
                g={n:(F(rng.randrange(-13,14)),F(rng.randrange(-13,14)))
                    for n in range(2*N-1,6*N+2,2)}
                g.update({n:(F(rng.randrange(-13,14)),F(rng.randrange(-13,14)))
                          for n in range(2*N,6*N+1,2)})
                z=max(derivative_bounds(g))
                g={n:(u*eta/z,v*eta/z) for n,(u,v) in g.items()}
                assert abs(inner(f,g))<=eta*w["scale"]
                assert abs(normalized_area(f,g)-normalized_area(h,g))<=w["area_gap_all_masks"]
                assert abs(origin_intensity(f,g)-origin_intensity(h,g))<=w["intensity_gap_all_masks"]
                wtests+=1
    nulls=0
    for M in range(1,9):
        modes=range(2*M+2,6*M+4,2)
        masks=[]
        for _ in range(M):
            g={n:(F(rng.randrange(-5,6)),F(rng.randrange(-5,6))) for n in modes}
            z=max(derivative_bounds(g))
            masks.append({n:(u*eta/z,v*eta/z) for n,(u,v) in g.items()})
        f=exact_mask_null(masks,first=2*M+2,stop=6*M+2)
        assert f and all(inner(f,g)==0 for g in masks)
        assert all(origin_intensity(f,g)==origin_intensity(negate(f),g) for g in masks)
        nulls+=1
    # The deterministic policy branches on its actual intensity history.
    # These two centered bodies trace the same exact branch.
    def policy(read):
        history=[read({})]
        for k in range(1,6):
            n=2*k if history[-1]>=F(1,5) else 12+2*k
            g=cosine_or_sine_mask(n,eta,k%2!=0)
            history.append(read(g))
        return tuple(history)
    f={14:(F(1,10**5),F(2,10**5))}
    assert policy(lambda g:origin_intensity(f,g))==policy(lambda g:origin_intensity(negate(f),g))
    # An unprotected mode does not have the same small dual budget as a
    # localized high band; its matched mask reads an exact inner product.
    n=40
    f={n:(F(1,10**7),F(0))}
    g=cosine_or_sine_mask(n,eta)
    assert normalized_area(f,g)-normalized_area(negate(f),g)==eta*F(1,10**7*n*n)
    print(f"PASS #789/A312: {profiles} full exact profiles vs independent area "
          f"integration, {wtests} exact convex blind-mask tests, {nulls} exact "
          "finite query nulls, one adaptive branch and one matched-frequency control.")
    minkowski_run()

if __name__=="__main__":
    run()
