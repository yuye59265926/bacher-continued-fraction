"""Author replay #692 / A215 (all exact rational, no independent verification claim)."""
from fractions import Fraction as Q
from itertools import pairwise, product
try:
    import t_tool_2026_radial_fusion as T
except ModuleNotFoundError:
    from importlib.util import spec_from_file_location,module_from_spec
    from pathlib import Path
    spec=spec_from_file_location("t_tool_2026_radial_fusion",
        Path(__file__).with_name("t-tool-2026-radial-fusion.py"))
    T=module_from_spec(spec)
    spec.loader.exec_module(T)

def main():
    cases=positive=gapchecks=increments=sharp=phasecases=0
    for d,c,M2 in [(Q(1,8),Q(3,8),Q(2)),(Q(3,16),Q(5,16),Q(2)),
                   (Q(1,8),Q(3,8),Q(4)),(Q(0),Q(1,4),Q(2))]:
        edge=d*d/(c*c*M2)
        for R in [Q(j,97) for j in range(1,97)]:
            assert T.threshold_case_sq(R,M2,d,c)==((R>edge)-(R<edge))
            cases+=1
        if edge:
            assert T.threshold_case_sq(edge,M2,d,c)==0
            cases+=1
    d,c,rho=Q(1,8),Q(3,8),Q(1,4)
    RR=T.two_step_chain_sq(rho**2,2,1+rho**2,d,c)
    assert RR==(Q(17,32),Q(2,17))
    seq=[rho**j for j in range(2,58)]
    data=[]
    for r in seq:
        data.append(T.euclidean_radius_sq(r,r))
        data.append(T.euclidean_radius_sq(r,r*rho))
    for i,(a,b) in enumerate(pairwise(data)):
        assert b/a==RR[i%2] and (d/c)**2<b/a<1
        positive+=1
    assert rho<d/c # either marginal used alone falls below the old threshold
    # Exact critical-width check using the l1 model, whose critical ratio is rational.
    d,c,rho=Q(1,8),Q(3,8),Q(1,6)
    for n in range(1,53):
        r=rho**n
        W=T.arc_height(-1,r,d,c)-c*2*r*rho
        assert W==r*r/(1+4*r)>0
        sharp+=1
    # Genuine Euclidean invisible gaps from rho=5/12, d/c=3/5.
    # Use 99/70, a rational STRICT upper bound on sqrt(2).
    rho,d,c,Mup=Q(5,12),Q(3,16),Q(5,16),Q(99,70)
    assert Mup*Mup>2 and c*Mup*rho<d
    radii=[rho**n for n in range(2,21)]
    A=[];B=[]
    for n,(r,s) in enumerate(pairwise(radii)):
        lo=c*Mup*s
        hi=d*r
        assert lo<hi<T.arc_height(-1,r,d,c)
        w=Q(1,2**(n+2))
        A.append(((2*lo+hi)/3,w));B.append(((lo+2*hi)/3,w))
    for ti,ri in product(radii,radii):
        V2=T.euclidean_radius_sq(ti,ri)
        for (lo,_),(hi,_) in zip(A,B):
            # Every moved atom is entirely below or entirely above this true band.
            assert hi**2 < d*d*V2 or lo**2 > c*c*V2
            gapchecks+=1
    def cdf(q,data):
        return q+sum(w for s,w in data if s<=q)
    for t,r in pairwise(radii):
        v=Q(13,12)*t
        assert v*v==T.euclidean_radius_sq(t,r)
        pts=[-Q(j,14) for j in range(13,0,-1)]
        for x,y in pairwise(pts):
            assert T.arc_increment(x,y,v,d,c,lambda q:cdf(q,A))==T.arc_increment(x,y,v,d,c,lambda q:cdf(q,B))
            increments+=1
    assert all(cdf((a+b)/2,A)!=cdf((a+b)/2,B) for (a,_),(b,_) in zip(A,B))
    # Beyond the easy regime, an INTERNAL gap can defeat overlapping band endpoints.
    rr=Q(169,400); d_over_c=Q(17,20)
    assert 2*rr>d_over_c**2 and Q(1,2)*(1+rr)<d_over_c**2
    assert T.phase_gap_bracket_sq(rr,20)==(Q(800,569),Q(800,569))
    for rho in [Q(1,4),Q(13,20),Q(3,4),Q(4,5),Q(9,10),Q(19,20)]:
        rr=rho*rho; prev_low=Q(1); prev_high=1/rr
        for depth in range(5,25):
            low,high=T.phase_gap_bracket_sq(rr,depth)
            assert prev_low<=low<=high<=prev_high
            prev_low,prev_high=low,high
            phasecases+=1
    print(f"cyclic effective-gap brackets={phasecases}")
    print(f"sharp-threshold cases={cases}; exact Euclidean chain steps={positive}; "
          f"radial gap comparisons={gapchecks}; actual increment matches={increments}; "
          f"exact equality-scale gap widths={sharp}")
if __name__=="__main__":
    main()
