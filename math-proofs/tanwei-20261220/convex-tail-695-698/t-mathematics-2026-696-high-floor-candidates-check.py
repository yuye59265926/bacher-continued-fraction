"""Author exact replay #696/A219."""
from fractions import Fraction as Q
from itertools import product,pairwise
try:
    import t_tool_2026_high_floor_candidates as T
except ModuleNotFoundError:
    from importlib.util import spec_from_file_location,module_from_spec
    from pathlib import Path
    spec=spec_from_file_location("t_tool_2026_high_floor_candidates",
        Path(__file__).with_name("t-tool-2026-high-floor-candidates.py"))
    T=module_from_spec(spec)
    spec.loader.exec_module(T)

def main():
    pred=powergap=threshold=critical=near=0
    for r,s in [(Q(1,4),Q(1,2)),(Q(3,5),Q(2,3)),(Q(3,4),Q(4,5)),(Q(1,10),Q(1,10))]:
        tl=[r**n for n in range(60)]+[Q(0)]
        for off in (Q(1),Q(3,4),Q(7,11)):
            rl=[off*s**n for n in range(60)]+[Q(0)]
            pairs=sorted({x+y for x in tl for y in rl})
            for W in (Q(1,11),Q(2,7),Q(11,30),Q(4,5),Q(19,20),Q(1),Q(5,3)):
                best,pair,n=T.power_predecessor(W,1,off,r,s)
                assert 0<sum(pair)==best<W and n>0
                assert best==max(v for v in pairs if v<W)
                pred+=1
    for base,k,l,off in product((Q(1,2),Q(2,3),Q(3,4),Q(4,5)),
                                 (1,2,3),(1,2),(Q(1),Q(3,4),Q(7,8))):
        r,s=base**l,base**k
        ans,D=T.certify_gap(r,s,k,l,off,24)
        assert ans is not None
        assert T.gap_bracket(r,s,k,l,off,D+3)==(ans,ans)
        assert T.gap_bracket(r,s,k,l,off*base**(k*l),D+2)==(ans,ans)
        for j in range(D+1):
            lo,hi=T.gap_bracket(r,s,k,l,off,j)
            assert lo<=ans<=hi
            powergap+=1
    one=T.certify_gap(Q(1,2),Q(1,4),2,1,1)
    other=T.certify_gap(Q(1,2),Q(1,4),2,1,Q(3,4))
    assert one==(Q(4,3),1) and other==(Q(7,5),1)
    assert Q(5,7)<Q(36,49)<Q(3,4)
    for n in range(1,31):
        factor=Q(1,4)**n
        # Aligned, phase 3 -> 4; staggered, phase 5/4 -> 7/4.
        for off,a,b,verdict in [(Q(1),3,4,True),(Q(3,4),Q(5,4),Q(7,4),False)]:
            best,_,_=T.power_predecessor(b*factor,1,off,Q(1,2),Q(1,4))
            assert best==a*factor and (best/(b*factor)>Q(36,49))==verdict
            threshold+=1
        # At alpha^2=3/4 the aligned gap becomes a STRICT physical blind gap.
        v=Q(2,2**n)
        for dep in (Q(1),Q(2)):
            actual_width=v*v/(dep+32*v)
            assert actual_width>0 and actual_width/v<v/dep
            critical+=1
    for n in range(1,38):
        factor=Q(1,10)**n
        W=Q(5,3)*factor
        B,P,_=T.power_predecessor(W,1,1,Q(1,10),Q(1,10))
        assert 2*factor>W and B==Q(11,10)*factor and B/W==Q(33,50)<Q(7,10)
        near+=1
    print(f"exact strict predecessors={pred}; finite phase brackets={powergap}; "
          f"true high-floor phase contrasts={threshold}; positive critical physical gaps={critical}; "
          f"overshoot failures={near}")
if __name__=="__main__":
    main()
