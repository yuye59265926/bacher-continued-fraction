"""Author exact replay #694/A217."""
from fractions import Fraction as Q
from math import isqrt
from itertools import product
try:
    import t_tool_2026_critical_geometric_events as T
except ModuleNotFoundError:
    from importlib.util import spec_from_file_location,module_from_spec
    from pathlib import Path
    spec=spec_from_file_location("t_tool_2026_critical_geometric_events",
        Path(__file__).with_name("t-tool-2026-critical-geometric-events.py"))
    T=module_from_spec(spec)
    spec.loader.exec_module(T)

def squared_band_member(v2,q,w,p):
    return q**p<v2<w**p

def main():
    period=physical=quadratic=arithmetic=0
    for p in (1,2):
        vals={}
        for r0 in (Q(1),Q(3,4),Q(5,7),Q(1,2)):
            ans=[T.superperiod_min_power(Q(1,4),Q(1,8),3,2,1,r0,Q(1,n),p)
                 for n in (9,37,111,1111)]
            assert all(x==ans[0] for x in ans)
            vals[r0]=ans[0]
            period+=len(ans)
        assert vals[1]==(Q(1,4)**p+Q(1,8)**p)
        assert vals[Q(3,4)]>vals[1]
    for p,rho,sigma,d,c in [(1,Q(1,10),Q(1,5),Q(3,20),Q(1,2)),
                            (2,Q(3,20),Q(1,5),Q(1,8),Q(1,2))]:
        assert rho**p+sigma**p==(d/c)**p
        # Both families at their critical normalized lower corner + varying split.
        for n,k,dep in product(range(6,18),(Q(0),Q(1,32),Q(2),Q(50)),(Q(1,2),Q(1),Q(2))):
            w=Q(1,2**n);v=w+k*w*w
            x=rho*w;y=sigma*v
            assert x<w and y<w
            q=T.q_at_event(w,d,c,dep)/c
            Y=(x**p+y**p)>q**p
            assert (T.signed_event(w,x,y,d,c,dep,p)>0)==Y
            # No hidden extra pair behind x,y; any >=w axis is excluded.
            assert any(squared_band_member(t**p+r**p,q,w,p)
                       for t in [w,x,rho*x,0] for r in [v,y,sigma*y,0])==Y
            assert T.gap_rate(w,v)==k
            if k==0:
                assert T.signed_event(w,x,y,d,c,dep,p)<0
            if k==50:
                assert T.signed_event(w,x,y,d,c,dep,p)>0
            physical+=1
        # Touch choices omitted from the germ dichotomy; fixed dep strict status flips.
        for n in range(8,35):
            w=Q(1,3**n)
            x,y=rho*w,sigma*(w+w*w)
            L=T.signed_event(w,x,y,d,c,Q(1,100),p)
            U=T.signed_event(w,x,y,d,c,Q(100),p)
            assert L<0<U
            quadratic+=1
    # Elementary badly-approximable model: near-pairs for sqrt(2).
    for n in range(1,351):
        m=isqrt(2*n*n)
        for M in (m,m+1):
            assert abs(2*n*n-M*M)>=1 and 2*n+M<=4*n
            arithmetic+=1
    print(f"superperiod invariance={period}; exact true events={physical}; "
          f"quadratic-depth flips={quadratic}; elementary integer separation={arithmetic}")
if __name__=="__main__":
    main()
