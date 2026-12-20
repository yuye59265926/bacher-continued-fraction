"""Author exact replay #698/A221."""
from fractions import Fraction as Q
from itertools import product,combinations
try:
    import t_tool_2026_multi_axis_cover as T
except ModuleNotFoundError:
    from importlib.util import spec_from_file_location,module_from_spec
    from pathlib import Path
    spec=spec_from_file_location("t_tool_2026_multi_axis_cover",
        Path(__file__).with_name("t-tool-2026-multi-axis-cover.py"))
    T=module_from_spec(spec)
    spec.loader.exec_module(T)

def check_witness(R,q,x):
    assert all(a<=b<=q for a,b in zip(R,x))
    K,F=T.finite_table(R,q)
    assert all(not q<T.dot(a,x)<1 for a in F)
    assert q*sum(r**K for r in R)<1-q
    for inds in product(range(-1,K+4),repeat=len(R)):
        cand=sum(xi*ri**j for xi,ri,j in zip(x,R,inds) if j>=0)
        assert not q<cand<1

def constructive(R,x,q):
    for v in x:
        if q<v<1:
            return v
    for a,b in combinations(x,2):
        if q<a+b<1:
            return a+b
    i=min(range(3),key=x.__getitem__)
    j,k=[j for j in range(3) if j!=i]
    if x[i]==q:
        N=1
        while x[j]*R[j]**N>=1-q:
            N+=1
        return q+x[j]*R[j]**N
    N=1
    while x[i]+x[j]*R[j]**N+x[k]*R[k]**N>q:
        N+=1
    a=b=N
    z=x[i]+x[j]*R[j]**a+x[k]*R[k]**b
    while z<=q and (a>1 or b>1):
        if a>1:
            a-=1
        else:
            b-=1
        nz=x[i]+x[j]*R[j]**a+x[k]*R[k]**b
        assert 0<nz-z<=q/4
        z=nz
    return z

def main():
    ratios=(Q(2,5),Q(3,7),Q(5,13))
    proves=witness=phase=clips=0
    for n in range(70,79):
        q=Q(n,100)
        yes,point,data=T.exact_cover(ratios,q)
        if q<=Q(19,25):
            assert yes is True and point is None
        assert yes is not None
        if yes:
            proves+=1
        else:
            check_witness(ratios,q,point)
            witness+=1
    for rr in combinations(ratios,2):
        yes,x,info=T.exact_cover(rr,Q(3,4))
        assert yes is False
        check_witness(rr,Q(3,4),x)
        witness+=1
    for rr,edge in [(Q(1,2),Q(1,2)),(Q(2,5),Q(2,5))]:
        yes,x,_=T.exact_cover((rr,),edge)
        assert yes is False and x==(edge,)
        check_witness((rr,),edge,x)
        assert T.exact_cover((rr,),edge-Q(1,100))[0] is True
        witness+=1
    for q in (Q(3,4),Q(19,25)):
        for grid in product(range(9),repeat=3):
            x=[r+(1-r)*Q(i,9) for r,i in zip(ratios,grid)]
            p=constructive(ratios,x,q)
            assert q<p<1
            phase+=1
    # A closed section of a cube can be a point or a face, not just full dimensional.
    V=frozenset(product((Q(0),Q(1)),repeat=3))
    E=((Q(1),Q(0),Q(0)),(Q(0),Q(1),Q(0)),(Q(0),Q(0),Q(1)))
    C=tuple((a,b) for u in E for a,b in [(u,Q(1)),(tuple(-x for x in u),Q(0))])
    for a,b,k in [((Q(1),Q(1),Q(1)),Q(0),1),((Q(1),Q(0),Q(0)),Q(0),4),
                  ((Q(1),Q(1),Q(1)),Q(1),4),((Q(1),Q(1),Q(1)),Q(1,2),4)]:
        Vs,_=T.clip(V,C,a,b)
        assert len(Vs)==k
        clips+=1
    assert T.exact_cover(ratios,Q(3,4),max_nodes=0)[0] is None
    print(f"uniform exact covers={proves}; actual bad phases={witness}; "
          f"constructive triple grid certificates={phase}; degenerate exact clips={clips}")
if __name__=="__main__":
    main()
