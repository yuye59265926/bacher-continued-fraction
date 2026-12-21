"""Cold author replay for #786/A309. Python standard library.
Place next to t-tool-2026-single-ring-angular-multiplex.py and run.
"""
from pathlib import Path
import runpy
from math import cos, sin, factorial, pi
from fractions import Fraction as F
from itertools import combinations

if "probe_plan" not in globals():
    globals().update({k:v for k,v in runpy.run_path(str(Path(__file__).with_name(
        "t-tool-2026-single-ring-angular-multiplex.py"))).items()
        if not k.startswith("__")})

def run():
    e=(0,2,4,8,24)
    o=(3,7,13)
    p=probe_plan(e,o)
    assert p["count"]==27 and p["generic_count"]==49
    assert 3 in p["witness_k"]    # 3+3 = 13-7 (true sum-difference overlap)
    x=angular_grid(p["count"])
    odd=[sum((k%5+1)*cos(k*a) for k in o) for a in x]
    odd2=[sum((k%7+1)*sin(k*a) for k in o) for a in x]
    dense=angular_grid(103)
    prod=[sum((k%5+1)*cos(k*a) for k in o)*sum((k%7+1)*sin(k*a) for k in o)
          for a in dense]
    for k in p["witness_k"]:
        assert abs(dft([u*v for u,v in zip(odd,odd2)],k)-dft(prod,k))<2e-12
    assert probe_plan((0,2,4,6,8,10,12),(3,5,7,9,11))["hiding_order"][3]==6
    assert probe_plan((2,6,12),(3,))["hiding_order"][3]==6
    count=0
    for oddm in combinations(range(3,12,2),2):
        P={(i+j)//2 for i in oddm for j in oddm}
        for evenm in combinations(range(0,18,2),2):
            out=probe_plan(evenm,oddm)
            E={k//2 for k in signed(evenm)}
            if E&P:
                assert out["count"] is None
                continue
            U={(i+j)//2 for i in signed(oddm) for j in signed(oddm)}
            T=signed(P)
            def exact(q):
                return (all((i-j)%q for i,j in combinations(E,2))
                        and all((i-j)%q for i in T for j in E)
                        and all((i-j)%q for i in T for j in U if i!=j))
            q=out["count"]
            assert exact(q) and not any(exact(k) for k in range(1,q))
            count+=1
    # Exact ingredients sufficient for all r<=1, sampled power series check.
    small=0
    for n in range(3,18,2):
        for m in range(3,18,2):
            assert F((n+1)*(m+1)*factorial(n)*factorial(m),2*factorial(n+m))<=F(4,5)
            for r in (.4,.7,1.):
                v=(r/2)**(n+m)/(factorial(n)*factorial(m))
                assert (-1)**(1+(n+m)//2)*pair_top_multiplier(n,m,r)>float(F(101,1280))*v
                small+=1
    # Independent check via actual bodies, differentiating numerical data with
    # polarization instead of relying on the analytic coefficient formula.
    mixed=0
    for r in (1.,2.7,3.4,dark_root(),3.9):
        for n,m in ((3,3),(3,5),(3,7),(5,5),(5,7)):
            if r==1. and n+m>10:
                continue  # don't mistake quadrature cancellation for a result
            t=.0004
            A={n:t};B={n:t}
            A[m]=A.get(m,0)+t;B[m]=B.get(m,0)-t
            x=angular_grid(33)
            y,_=directional_data(A,{},r,x)
            z,_=directional_data(B,{},r,x)
            got=dft([a-b for a,b in zip(y,z)],(n+m)//2)/(t*t)
            truth=pair_top_multiplier(n,m,r)
            assert abs(got-truth)<.008*abs(truth), (r,n,m,got,truth)
            mixed+=1
    # True pair paths, not just jets. Non-compensated t^2 versus compensated
    # t^4 and t^6. Never infer sharpness from these finite numerical checks.
    folds=[]
    for j,ts in enumerate(((.018,.009),(.012,.006),(.009,.006))):
        top=[]
        for t in ts:
            C,x,res=cosine_compensation(3,t,j,3.3,ngrid=43)
            for k in range(0,j+1):
                assert abs(dft(res,3*k))<4e-17
            newx=angular_grid(61)
            v,_=directional_data(C,{},3.3,newx,nquad=352)
            s,_=directional_data({}, {},3.3,newx,nquad=352)
            Z=[a-b for a,b in zip(v,s)]
            top.append(abs(dft(Z,3*(j+1))))
            assert top[-1] > 2e-15
        order=2*(j+1)
        relative=top[0]/top[1]/(ts[0]/ts[1])**order
        assert .68 < relative < 1.38, (j,top,relative)
        folds.append((order,tuple(top)))
    # Exact dark radial ambiguity has a numerical witness; exact existence
    # is the radial real analytic inverse theorem in the paper.
    r=dark_root()
    def realdisk(s):
        return s*bessel(1,r*s)/r
    s1=1+.001; a=abs(realdisk(s1))
    l,u=.99,1.
    for _ in range(45):
        b=(l+u)/2
        if realdisk(b)>a:
            l=b
        else:
            u=b
    s2=(l+u)/2
    assert s2<1<s1 and abs(realdisk(s1)**2-realdisk(s2)**2)<1e-17
    print(f"PASS #786/A309: 360 exact sparse plans/conflicts ({count} accepted), "
          f"{small} small-radius coefficient checks, {mixed} real-boundary "
          f"polarizations, compensation orders {tuple(o for o,_ in folds)}, "
          f"and one radial dark ambiguity.")
    print("Compensation coefficient magnitudes:",folds)

if __name__=="__main__":
    run()
