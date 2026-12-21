"""Author replay #745 / A268; compare to exact A267 cycle algorithm."""
from fractions import Fraction as F
from pathlib import Path
from random import Random
import importlib.util
import sys

def load(name,file):
    if name in sys.modules:
        return sys.modules[name]
    spec=importlib.util.spec_from_file_location(name,Path(__file__).with_name(file))
    m=importlib.util.module_from_spec(spec)
    sys.modules[name]=m
    spec.loader.exec_module(m)
    return m

model=load("reversible_exit_geometry","t-tool-2026-reversible-exit-geometry.py").model
baseline=load("exit_lumping_minimax","t-tool-2026-exit-lumping-minimax.py")


def checks(m):
    U=m.leaks
    H,D=m.hit_before_exit,m.ratio_edges
    for i,v in enumerate(U):
        for j,w in enumerate(U):
            assert max(r[i]/r[j] for r in m.exit_rows)==D[i][j]
            assert min(r[i]/r[j] for r in m.exit_rows)==m.exit_rows[w][i]/m.exit_rows[w][j]
            assert H[i][j]==m.exit_rows[v][j]/m.exit_rows[w][j]
            assert all(H[i][j]>=H[i][k]*H[k][j] for k in range(len(U)))
    check=baseline.optimal_center(m.exit_rows)
    if m.center:
        c=m.center
        assert c.factor_sq**check.degree==check.radicand**2
        assert baseline.distortion(m.exit_rows,m.nominal_leak_weights)==c.stationary_factor
        for i in range(len(U)):
            assert c.weight_sq[i]*sum(c.ground_conductance)==(
                c.ground_conductance[i]**2*c.ground_resistance[i])
            for j in range(len(U)):
                q=(c.ground_resistance[i]+c.ground_resistance[j]-c.pair_resistance[i][j])/2
                assert q>0
                assert c.gauge_slack_sq[i][j]==c.factor_sq*q*q/(
                    c.ground_resistance[i]*c.ground_resistance[j])


def run():
    m=model([["1/2","1/2"],["1/3","2/3"]],["1/4","1/5"])
    assert m.center.factor_sq==F(12,5) and m.center.unique
    assert m.center.weight_sq[0]/m.center.weight_sq[1]==F(20,27)
    checks(m)

    Q=[[F(1,2),F(1,2),0],[0,F(1,2),F(1,2)],[F(1,2),0,F(1,2)]]
    m=model(Q,[F(1,2),F(1,2),0])
    assert m.trace==((F(1,2),F(1,2)),(F(1,2),F(1,2)))
    assert m.trace_reversible and m.center.factor_sq==4
    checks(m)
    m=model(Q,[F(1,2)]*3)
    assert not m.trace_reversible and m.center is None
    checks(m)
    assert baseline.optimal_center(m.exit_rows).radicand==64

    P=[[F(3,4),F(1,4),0],[F(1,4),F(1,2),F(1,4)],[0,F(1,4),F(3,4)]]
    m=model(P,[F(1,4)]*3)
    assert m.center.diameter_pairs==((0,2),) and not m.center.unique
    checks(m)
    P[0][0]-=F(1,100)
    P[0][2]+=F(1,100)
    m=model(P,[F(1,4)]*3)
    assert not m.trace_reversible
    c=baseline.optimal_center(m.exit_rows)
    assert c.degree==2    # reversibility is sufficient, not necessary here
    checks(m)

    p=F(1,4)
    m=model([[1-p,p],[p,1-p]],[F(1,2),p*p])
    assert m.center.factor_sq==F(15,4) and m.center.stationary_factor==3
    checks(m)

    rng=Random(745)
    for directed in (False,True):
        for _ in range(55):
            n=rng.randint(2,6)
            S=[[0]*n for _ in range(n)]
            for i in range(n):
                for j in range(i,n):
                    S[i][j]=rng.randint(1,7)
                    S[j][i]=rng.randint(1,7) if directed and i!=j else S[i][j]
            Q=[[F(v,sum(row)) for v in row] for row in S]
            a=[rng.randint(0,3) for _ in range(n)]
            if not any(a):
                a[0]=1
            s=[Q[i][i]*F(x,5) for i,x in enumerate(a)]
            if not directed:
                assert model(Q,s).trace_reversible
            checks(model(Q,s))

if __name__=="__main__":
    run()
    print("#745 / A268: resistance formula, nonunique center, nonreversible trace control,")
    print("110 rational cases checked against exact general cycle optimization.")
