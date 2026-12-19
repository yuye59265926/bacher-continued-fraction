#!/usr/bin/env python3
"""Author replay #491: exact certificates and finite-sampling identities."""
from fractions import Fraction as F
from itertools import product
from exchangeable_arc_lower import bessel, clone, fourier, pi_bracket, quartic_k4, verify


def inequalities():
    p,P=pi_bracket()
    t=F(89,25)
    assert bessel(t*t)[1]<F(-1,3)  # one witness works for all n>=4
    low=F(fourier("infty",t)["per_edge_lower"])
    assert F("0.16113026")<low<F("0.16113028")
    assert F(".7836436")<48*low/(P*P)<F(".7836438")
    assert not fourier(2,t)["fourier_gain_proved"]
    assert not fourier(3,t)["fourier_gain_proved"]
    assert F(fourier(2,t)["per_edge_lower"])==0
    assert 0<p*p/144-F(fourier(3,t)["per_edge_lower"])<F(1,10**12)
    for n in (4,5,8,20,100,500):
        result=fourier(n,t)
        assert result["fourier_gain_proved"]
    assert 6*F(fourier(4,F(169,50))["per_edge_lower"])>F("0.57104")
    x=F(quartic_k4()["total_lower"])
    assert F("0.57313815")<x<F("0.57313816")
    w=clone(4,x/6,F("0.60669447")/6)
    assert F(w["per_edge_infty_lower"])==x/6
    assert F(w["per_edge_infty_upper"])>F("0.16113026")
    for bad in ({"n":1,"frequency":1},{"n":4,"frequency":-1},
                {"n":4,"frequency":100,"order":2},
                {"mode":"k4_quartic","delta":"1/100"}):
        try: verify(bad)
        except ValueError: pass
        else: raise AssertionError("invalid or uncertified input accepted")
    print("finite/infinite Fourier, quartic and propagation certificates accepted; 4 bad inputs rejected")
    print(f"K4 quartic={float(x):.14f}; large clique lower/edge={float(low):.14f}; ratio>{float(48*low/(P*P)):.10f}")


def sampling_identities():
    num=0
    # Arbitrary deterministic old directed compatible-type costs, and a
    # diagonal collision penalty. Enumeration of every ordered pair certifies
    # the affine formula independent of uniformity of the actual old costs.
    for n in range(2,24):
        for b in (F(0),F(1,8),F(7,11),F(1)):
            for seed in range(9):
                ff=lambda i,j:F((i*i+3*j+7*i*j+seed)%53,53)
                a=sum((ff(i,j) for i,j in product(range(n),repeat=2) if i!=j),F(0))/(n*(n-1))
                direct=sum((ff(i,j) if i!=j else b for i,j in product(range(n),repeat=2)),F(0))/(n*n)
                assert direct==(1-F(1,n))*a+b/n
                num+=1
    # If all cross-type edges use independent indices in *different* types,
    # no collision adjustment occurs. A negative within-type edge is different:
    # at n=2 a finite cost 0 meets a positive n=3 cycle lower certificate.
    assert F(fourier(3,1)["per_edge_lower"])>0
    print(f"{num} exact without/with-replacement cost identities; positive and zero collision controls")


if __name__=="__main__":
    inequalities()
    sampling_identities()
