"""Exact author replay #699/A222."""
from fractions import Fraction as Q
from itertools import permutations
from random import Random
try:
    import t_tool_2026_four_direction_stability as T
except ModuleNotFoundError:
    from importlib.util import spec_from_file_location,module_from_spec
    from pathlib import Path
    spec=spec_from_file_location("t_tool_2026_four_direction_stability",
        Path(__file__).with_name("t-tool-2026-four-direction-stability.py"))
    T=module_from_spec(spec)
    spec.loader.exec_module(T)

def match(P,R):
    return min(max([max(abs(P[i][j]-R[a[i]][j]) for j in (0,1)) for i in range(len(P))] or [0])
               for a in permutations(range(len(P))))

def main():
    polynomials=[
        lambda t:-(2*t-1)**2,
        lambda t:t*(t-2)**2,
        lambda t:-4*t*(t-1),
        lambda t:(t-1)*(t+1)**2,
        lambda t:(t-1)*(t+1)**2,
        lambda t:-4*t*(t-1),
    ]
    cases=list(T.latin_cases()); assert len(cases)==6
    det=witness=stability=near=0
    for c,f in zip(cases,polynomials):
        for t in [Q(-3),Q(-1),Q(0),Q(1,2),Q(1),Q(2),Q(3),Q(5,7)]:
            M=T.matrix(t,c)
            assert T.determinant(M)==f(t)
            if t in (-1,Q(1,2),2) and f(t)==0:
                assert T.eliminate(M)[0]==4
            det+=1
    for t in sorted(set(Q(n,k) for n in range(-15,16) for k in range(1,8))-{Q(0),Q(1)}):
        P,R=T.exact_collision_witness(t)
        m=4 if t in (-1,Q(1,2),2) else 5
        assert len(P)==len(R)==m and len(set(P+R))==2*m
        assert T.eps_projection(P,R,t)==0
        witness+=1
    rng=Random(694)
    for t in (Q(-3),Q(-11,10),Q(8,15),Q(19,10),Q(21,10),Q(3)):
        C=T.stability_bound(t)
        for n in (1,2,3,4):
            for _ in range(18):
                P=tuple((rng.randrange(-6,7),rng.randrange(-6,7)) for i in range(n))
                if rng.randrange(2):
                    R=tuple((x+Q(rng.randrange(-1,2),23),y+Q(rng.randrange(-1,2),23)) for x,y in P)
                else:
                    R=tuple((rng.randrange(-6,7),rng.randrange(-6,7)) for i in range(n))
                assert match(P,R)<=C*T.eps_projection(P,R,t)
                stability+=1
    for h in (-1,Q(1,2),2):
        P,R=T.exact_collision_witness(h)
        assert match(P,R)>=1
        for k in range(4,20):
            t=h+Q(1,2**k)
            e=T.eps_projection(P,R,t)
            assert 0<e<=6*abs(t-h)
            for c,f in zip(cases,polynomials):
                if f(h)==0:
                    # Inverse matrix itself has first-order pole on near values.
                    assert abs(t-h)*T.inverse_norm(T.matrix(t,c))<=12
            near+=1
    print(f"Latin determinant evaluations={det}; exact threshold witnesses={witness}; "
          f"finite stability sample pairs={stability}; harmonic pole samples={near}")

if __name__=="__main__":
    main()
