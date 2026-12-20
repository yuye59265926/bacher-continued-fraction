"""Author's exact replay for #689/A212 (not Lean or independent review)."""
from fractions import Fraction as F
try:
    import t_tool_2026_leaf_gauge_overlap as tool
except ModuleNotFoundError:
    from importlib.util import spec_from_file_location, module_from_spec
    from pathlib import Path
    spec = spec_from_file_location("t_tool_2026_leaf_gauge_overlap",
        Path(__file__).with_name("t-tool-2026-leaf-gauge-overlap.py"))
    tool = module_from_spec(spec)
    spec.loader.exec_module(tool)
jump_roof,rank3_witness,window_mass,coincident_jump=(
    tool.jump_roof,tool.rank3_witness,tool.window_mass,tool.coincident_jump)

def main():
    supports=rank_controls=finite=clusters=atoms=0
    for d in (F(0), F(1,8)):
        values=[d+F(i,256) for i in range(1,65)]
        roof=[jump_roof(s,d) for s in values]
        for i,(x,p,z) in enumerate(roof):
            assert 0 < p and 0 <= z and p+z <= 1
            assert all(p*xx+z<=ss for ss,(xx,_,_) in zip(values,roof))
            assert p*x+z==values[i]
            assert max(F(0),x)<=values[i]
            if i:
                assert x>roof[i-1][0] and p>roof[i-1][1]
            supports+=len(roof)
        b=d+F(1,8); x,beta,_=jump_roof(b,d)
        assert x==-4 and beta==F(1,64)
        left=F(1,65)
        for r in [F(1,2**k) for k in range(1,22)]:
            q=r*b; n=q/2; atom=q/3
            ca,cb=coincident_jump(left,beta,n,atom,y_mass=2*r,z_mass=3*r)
            assert ca>0 and cb>0
            assert ca+cb==(beta*(n+atom)-left*n)*r*r
            atoms+=1
    # Show structural rank3 across three different genuine jumps, but rank1
    # at four different genuine leaves if all test points lie above their jumps.
    for scales in [F(k,17) for k in range(1,32)]:
        r=[scales*a for a in (F(1),F(9,8),F(5,4))]
        q=[scales*a for a in (F(1,9),F(2,15),F(3,20),F(1,6))]
        matrix=[[1/jump_roof(w/a)[1] for w in q] for a in r]
        ans=rank3_witness(matrix)
        assert ans is not None and ans[2]==F(253753,2304)
        ri,ci,v=ans
        # independent Leibniz parity evaluation
        from itertools import permutations
        a=[[matrix[i][j] for j in ci] for i in ri]
        direct=F(0)
        for p in permutations(range(3)):
            sign=(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))
            direct+=sign*a[0][p[0]]*a[1][p[1]]*a[2][p[2]]
        assert v==direct
        pts=[scales*a for a in (F(1,6),F(3,16),F(1,5),F(7,32))]
        rows=[[1/jump_roof(w/a)[1] for w in pts] for a in r]
        assert rank3_witness(rows) is None
        assert all(rows[i][j]*rows[0][0]==rows[i][0]*rows[0][j]
                   for i in range(len(r)) for j in range(len(pts)))
        rank_controls+=2
    # Smooth rank1 finite window ambiguity: two genuine nonproportional cdfs;
    # same third weights and all level differences in this window agree.
    N=lambda q:q
    N2=lambda q:q+F(1,256)/q**2
    points=[F(i,192) for i in range(48,65)]
    assert all(N2(b)>N2(a)>0 for a,b in zip(points,points[1:]))
    assert N2(points[0])/N(points[0])!=N2(points[-1])/N(points[-1])
    for r in (F(1), F(9,8), F(5,4), F(3,2)):
        for i,p in enumerate(points):
            for q in points[i+1:]:
                pp,qq=(p/r)**2,(q/r)**2
                assert window_mass(pp,qq,N(p),N(q))==window_mass(pp,qq,N2(p),N2(q))
                finite+=1
    # An exact purely atomic non-dense support pattern with bounded-ratio clusters.
    kappa=F(9,8)
    for n in range(1,39):
        a=F(8,9)**n; lower=a/kappa; upper=a*kappa
        leaves=[a*(1+F(1,2**(j+4))) for j in range(20)]
        assert all(lower<a<r<upper for r in leaves)
        assert all(x>y>a for x,y in zip(leaves,leaves[1:]))
        assert a*(1+F(1,16)) < upper
        # Every u in [a,upper] can use cluster center a in [u/kappa,kappa*u].
        for j in range(7):
            u=a+(upper-a)*F(j,6)
            assert u/kappa<=a<=kappa*u
            assert 2>kappa*kappa # valid for d=1/8,c=3/8 (ratio 3)
            clusters+=1
    print(f"tangent comparisons={supports}; rank controls={rank_controls}; "
          f"rank-one matching finite differences={finite}; atomic jump splits={atoms}; "
          f"cluster-window exact samples={clusters}")
if __name__=="__main__":
    main()
