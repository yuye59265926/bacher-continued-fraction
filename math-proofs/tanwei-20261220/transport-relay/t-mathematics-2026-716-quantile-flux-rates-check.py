"""Exact author replay for one-dimensional flux and density rates."""
from fractions import Fraction as F
from importlib.util import spec_from_file_location,module_from_spec
from pathlib import Path
import sys
try:
    import t_tool_2026_quantile_flux_rates as t
except ModuleNotFoundError:
    name="t_tool_2026_quantile_flux_rates"
    spec=spec_from_file_location(name,
        Path(__file__).with_name("t-tool-2026-quantile-flux-rates.py"))
    t=module_from_spec(spec)
    sys.modules[name]=t
    spec.loader.exec_module(t)


def main():
    U,V=((0,1),),((1,1),)
    M=((0,1,1),)
    n=0
    for p in range(1,7):
        assert t.flux_energy(M,U,V,p)==1
        for k in range(1,81):
            s=F(k,80)
            cost=t.mixture_cost(M,(),U,V,s,p)
            if s<=F(1,2):
                e=(s/(1-s))**p*(1-2*p*s/(p+1))
            else:
                e=2*s-1+2*(1-s)/(p+1)
            assert cost==e
            n+=1
    B=((0,1,F(1,2)),(2,3,F(1,2)))
    assert t.flux_energy(B,U,((3,1),),2)==float("inf")
    assert t.flux_energy(B,U,V,2)==2
    assert t.flux_energy((),U,V,1)==1
    assert t.flux_energy((),U,V,2)==float("inf")
    s=F(1,200)
    C=t.mixture_cost(B,(),U,((3,1),),s,2)
    assert C/s>1  # positive linear tangent across the zero-density gap
    C=t.mixture_cost(B,(),U,V,s,2)
    assert 2<C/s**2<F(201,100)
    B=((0,1,F(1,2)),)
    assert t.flux_energy(B,U,V,2)==2
    C=t.mixture_cost(B,((F(1,2),F(1,2)),),U,V,s,2)
    assert F(19,10)<C/s**2<F(201,100)
    # Both non-pure contaminants and disconnected background:
    # signed CDF flux cancels exactly on the middle gap.
    B=((0,1,F(1,2)),(2,3,F(1,2)))
    P=((0,F(1,2)),(3,F(1,2)))
    Q=((1,F(1,2)),(2,F(1,2)))
    assert t.flux_energy(B,P,Q,3)==1
    assert F(99,100)<t.mixture_cost(B,(),P,Q,s,3)/s**3<F(103,100)
    assert t.endpoint_regime(0,0,4)==(4,0)
    assert t.endpoint_regime(1,0,2)==(2,1)
    assert t.endpoint_regime(1,0,4)==(3,0)
    assert t.endpoint_regime(6,2,2)==(F(9,7),0)
    s,v=t.sqrt_quantile_p4(F(9999,10000))
    assert F(499,1000)<v/s**3<F(501,1000)
    print("PASS",n,"exact histogram/quantile checks; singular base, zero-density "
          "gap cancellation, phase exponents and sqrt-quantile p=4 coefficient")
    
if __name__=="__main__":
    main()
