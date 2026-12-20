"""Author replay of #691/A214; exact rational plateau and leaf checks."""
from fractions import Fraction as Q
from itertools import pairwise
try:
    import t_tool_2026_true_leaf_anchoring as T
except ModuleNotFoundError:
    from importlib.util import spec_from_file_location,module_from_spec
    from pathlib import Path
    spec=spec_from_file_location("t_tool_2026_true_leaf_anchoring",
        Path(__file__).with_name("t-tool-2026-true-leaf-anchoring.py"))
    T=module_from_spec(spec)
    spec.loader.exec_module(T)

def main():
    plateaus=smoothing=matches=full=absolute=blocked=0
    m0=T.smooth_joint(0)
    ml,mh,s0,e=T.smooth_constants(1)
    top_margin=mh*(T.u(0)-T.u(1))*(1-s0-e)
    assert mh==m0 and top_margin>Q(1,10) and m0+T.C<1
    for n in range(1,160):
        ml,mh,center,eps=T.smooth_constants(n)
        assert ml<T.slope(n)<mh
        assert 0<eps<center<1-eps
        # The symmetric smooth switch's exact mean is 1-center.
        assert ml+(mh-ml)*(1-center)==T.slope(n)
        smoothing+=1
    for n in range(4,65):
        r=T.r(n); L=T.physical_bottom(n); U=T.top(n)
        overlap=T.top(n+1)-L
        assert overlap==12*r**3/((1-8*r)*(1+4*r))>0
        assert T.top(n+2)<L<T.top(n+1)<T.exclusive_point(n)<T.physical_bottom(n-1)<U
        assert overlap/r < T.b(n-1)-T.b(n)
        assert overlap/T.r(n+1)<T.C-T.b(1)
        ml,mh,s0,eps=T.smooth_constants(n)
        assert overlap/r < ml*(T.u(n-1)-T.u(n))*(s0-eps)
        assert overlap/T.r(n+1)<top_margin
        plateaus+=1
        for smooth in (False,True):
            low,high=(T.smooth_joint(n),T.smooth_joint(0)) if smooth else (T.slope(n),T.slope(1))
            an,dn=T.coefficients(n,smooth)
            aa,dd=T.coefficients(n+1,smooth)
            B=Q(1,2**(n+1)); R=1+Q(1,2**((n+1)//2))
            assert 1<an<3 and an*B+dn/low==aa*B+dd/high==R*B
            assert (dn==0) == (n%2==0)
            matches+=1
        qpoints={L+(U-L)*Q(j,18) for j in range(1,18)}
        qpoints|={r*T.b(j) for j in range(1,n) if L<r*T.b(j)<U}
        qpoints|={T.exclusive_point(n), L+overlap/2}
        qpoints=sorted(qpoints)
        w=Q(1,2**n)
        a,d=T.coefficients(n)
        if n%2==0:
            tt=T.exclusive_point(n)
            left,right=T.polygon_read(n,tt,tt)
            assert left==right>0
            absolute+=1
        else:
            tt=T.exclusive_point(n)
            left,right=T.polygon_read(n,tt,tt)
            assert left>0 and right>0 and right-left==w*d/(6*a)<0
            assert T.polygon_read(n,(tt+L)/2,tt)==(0,0)
            blocked+=1
        # These are exactly the allowed second-color support heights.
        for m in range(4,68,2):
            t=T.exclusive_point(m)
            if n!=m:
                assert t<L or t>U
            pairs=[T.polygon_read(n,q,t) for q in qpoints]
            for (p,P),(q,Qq) in pairwise(pairs):
                assert Qq-P==q-p
                full+=1
            if n%2==1 and t<L:
                assert all(new-old==w*d/(6*a) for old,new in pairs)
    print(f"actual overlap plateaus={plateaus}; exact smooth-average profiles={smoothing}; "
          f"cross-leaf gauge matches={matches}; mixed increment equalities={full}; "
          f"observed genuine anchors={absolute}; forbidden crossing controls={blocked}")

if __name__=="__main__":
    main()
