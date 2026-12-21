"""Cold author replay #795/A318. Standard library; tool same directory."""
from pathlib import Path
from random import Random
import runpy

if "rounded_certificate" not in globals():
    globals().update({k:v for k,v in runpy.run_path(str(Path(__file__).with_name(
        "t-tool-2026-adaptive-spectral-rounding.py"))).items()
        if not k.startswith("__")})


def run():
    base=tuple(F(j,1000) for j in range(1,40))
    v=base+tuple(-x for x in base)+(F(1,10**6),F(-2,10**6))
    zero=rounded_certificate(v,24,F(1,10**7))
    assert zero["tv"]==0 and zero["same_basis_op_correction"]==F(1,2*10**6)
    assert zero["pairing_bound"] is not None
    v=(F(1),F(-1),F(1,2)+F(1,10**6),F(-1,2),F(1,3),F(-1,3))
    almost=rounded_certificate(v,1,F(1,10))
    assert 0<almost["tv"]<F(1,len(v))
    assert 2*almost["same_basis_op_correction"]<=almost["pairing_bound"]
    bad=rounded_certificate((1,)*12,4)
    assert bad["tv"]==1 and bad["pairing_bound"] is None
    R=Random(795)
    balanced=0
    for n in (8,16,31,60):
        for j in range(20):
            a=[F(R.randrange(-60,61),1000) for k in range(n)]
            if j%2:
                js=a[:n//2];a=js+[-x for x in js]+([0] if n%2 else [])
            p=rounded_certificate(a,max(1,n//4),F(1,20*n))
            if p["pairing_bound"] is not None:
                assert 2*p["same_basis_op_correction"]<=p["pairing_bound"]
                balanced+=1
    assert balanced>=40
    for n in (50,100,200,500,1000):
        M=n*n//2
        p=obstruction_budget(n,M)
        assert p["tests"]==(n+1)//2-1
        assert p["op_correction_upper"]<=F(11,n*isqrt(n))
        if n>=100:
            assert p["inverse_lipschitz_lower"]>=F(n*isqrt(n),22)
    cases=0
    for n in (6,8,12,20,32,48,64):
        A=explicit_even_fixture(n)
        vs=A["frame"]
        D=A["kernel_diagonal"];K=A["paired_diagonal"]
        assert len(vs)==n*n//2 and A["F_separation_sq_for_2P"]>F(1,2)
        assert A["op_correction"]<=F(3,4*n*isqrt(n))
        for v in vs:
            assert sum(d*x*x for d,x in zip(D,v))==0
            gap=sum(k*x*x for k,x in zip(K,v))/sum(x*x for x in v)
            assert abs(gap)<=A["op_correction"]
            # Independent real projector pair assembled on its 2x2 blocks.
            s=0.;t=0.
            for j in range(n//2):
                a,b=map(float,v[2*j:2*j+2])
                k=float(K[2*j])
                p,q=sqrt((1+k)/2),sqrt((1-k)/2)
                s+=(p*a+q*b)**2
                t+=(q*a+p*b)**2
            norm=float(sum(x*x for x in v))
            s/=norm;t/=norm
            assert abs((s-t)-float(gap))<2e-15
            X=spectrum_two_band(n,n//2,s);Y=spectrum_two_band(n,n//2,t)
            assert max(abs(a-b) for a,b in zip(X,Y))<=2*abs(float(gap))+3e-15
        cases+=1
    print(f"PASS #795/A318: exact/partial/failing histograms, {balanced} "
          f"certified equal-mass matchings, 5 integer query budgets, "
          f"{cases} rational physical frame controls and their true two-band spectra.")

if __name__=="__main__":
    run()
