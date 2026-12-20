"""Author exact replay #693/A216."""
from fractions import Fraction as Q
from itertools import product, permutations
try:
    import t_tool_2026_two_invariant_cover as T
except ModuleNotFoundError:
    from importlib.util import spec_from_file_location,module_from_spec
    from pathlib import Path
    spec=spec_from_file_location("t_tool_2026_two_invariant_cover",
        Path(__file__).with_name("t-tool-2026-two-invariant-cover.py"))
    T=module_from_spec(spec)
    spec.loader.exec_module(T)

def main():
    bounds=signed=critical=gapchecks=poles=0
    for rho,d,k,g,yes,point in [
        (Q(1,4),Q(1,8),Q(3,2),4,True,None),
        (Q(1,5),Q(1,8),Q(3,2),4,False,Q(3,25)),
        (Q(1,2),Q(1,4),2,20,False,Q(9,20))]:
        for depth in range(2,15):
            inner,outer=T.profile_windows(rho,d,k,g,depth)
            assert T.circle_covers(inner,rho)==yes
            assert T.circle_covers(outer,rho)==yes
            if point is not None:
                assert not T.phase_covered(point,outer,rho)
            signed+=1
        for j,m in product(range(1,14),range(1,18)):
            t,r=rho**j,rho**m
            b0,b1,c0,c1=T.norm_rect(t,r,d,k)
            assert b0*b0<=d*d*(t*t+k*k*r*r)<=b1*b1
            assert c0*c0<=t*t+r*r<=c1*c1
            bounds+=1
    assert not T.circle_covers([(1,2)],Q(1,2))
    assert T.circle_covers([(Q(9,10),Q(8,5)),(Q(3,2),Q(21,10))],Q(1,2))
    # Exactly critical phase examples in a rational genuinely two-invariant model:
    # B=t/8+r/4, C=t+r in positive coordinates; global |t|,|r| gives true norms.
    # M_U=7/8, smallest axis floor=1/8, so rho=1/7.
    d,cmax,rho=Q(1,8),Q(7,8),Q(1,7)
    for n in range(1,38):
        s=rho**n
        lo,hi=T.true_window(d*s,s,1,4)
        assert cmax*s*rho==d*s and lo-d*s==s*s/(1+4*s)>0
        critical+=1
    # Strictly internal blind phase in Euclidean example, even against all finite
    # true coordinate pairs; rational certified outer bounds are used.
    rho=Q(1,2)
    for n in range(2,31):
        q=Q(9,20)*rho**n
        for i,j in product(range(max(0,n-3),n+5),repeat=2):
            b0,b1,c0,c1=T.norm_rect(rho**i,rho**j,Q(1,4),2)
            assert q<b0 or q>b1+c1/20
            gapchecks+=1
    # True finite common-window rank algebra: non-equal poles at three leaves.
    for s in [Q(1,2**k) for k in range(1,25)]:
        bs=[s*k for k in (Q(1,8),Q(5,32),Q(3,16))]
        qs=[s*k for k in (Q(1,4),Q(3,10),Q(1,3))]
        G=[[1/(q-b)**2 for q in qs] for b in bs]
        val=Q(0)
        for p in permutations(range(3)):
            sign=(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))
            val+=sign*G[0][p[0]]*G[1][p[1]]*G[2][p[2]]
        assert val!=0
        poles+=1
    print(f"signed circle families={signed}; exact norm brackets={bounds}; "
          f"true critical gap widths={critical}; internal blind comparisons={gapchecks}; "
          f"finite distinct-pole ranks={poles}")
if __name__=="__main__":
    main()
