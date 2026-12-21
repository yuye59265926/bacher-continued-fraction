"""#772 author replay: direct physical root responses and adaptive experiment audit."""
import importlib.util
from pathlib import Path
import sys
import sympy as sp


def load():
    if "a295" in sys.modules:
        return sys.modules["a295"]
    path=Path(__file__).with_name("t-tool-2026-dark-adaptive-single-return.py")
    spec=importlib.util.spec_from_file_location("a295",path)
    mod=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=mod
    spec.loader.exec_module(mod)
    return mod


a=load()
z=sp.Symbol("z",positive=True)
Q=sp.Rational


def b(m,W):
    n=len(m)
    L=sp.zeros(n)
    for (i,j),x in W.items():
        assert x>0
        L[i,i]+=x
        L[j,j]+=x
        L[i,j]-=x
        L[j,i]-=x
    B=z*sp.diag(*m)+L
    return sp.cancel(m[0]*B.minor_submatrix(0,0).det(method="domain-ge")/
                     B.det(method="domain-ge"))


def increase(W,e,d):
    W=dict(W)
    i,j=sorted(e)
    W[i,j]+=d
    return W


def curves(m,W,T,one=False,levels=(1,2)):
    singles=[]
    for e in T:
        item=[]
        for d in levels[:1] if one else levels:
            item.extend((d,b(m,increase(W,e,d))))
        singles.append(tuple(item))
    return b(m,W),tuple(singles)


def joint(m,W,T,needed,singles):
    return {(i,j):b(m,increase(increase(W,T[i],singles[i][0]),T[j],singles[j][0]))
            for i,j in needed}


# n=3 curves only; algorithm has not read the unknown third edge, or any mass.
m=(2,3,5)
T=((0,1),(0,2))
W={(0,1):1,(0,2):2,(1,2):4}
base,s=curves(m,W,T,one=True)
assert all(sp.Poly(sp.denom(x),z).degree()==3 for x in (base,s[0][1],s[1][1]))
plan=a.prepare(z,base,T,s)
assert plan.U.cols==3 and not plan.needed and a.finish(plan)==(m,W)

# A dark plane with three projective controlled directions: zero joint panels.
m=(1,1,1,1)
T=((0,1),(0,2),(0,3))
W={**dict.fromkeys(T,1),(1,2):2,(1,3):3,(2,3):4}
base,s=curves(m,W,T)
plan=a.prepare(z,base,T,s)
assert plan.U.cols==2 and plan.Y.cols==2 and plan.dark_den.degree()==2
assert not plan.needed and a.finish(plan)==(m,W)

# A scalar dark eigenspace (repeated antisymmetric modes): no joint panels.
W_equal={**dict.fromkeys(T,1),(1,2):2,(1,3):2,(2,3):2}
base,s=curves(m,W_equal,T)
plan=a.prepare(z,base,T,s)
assert plan.U.cols==2 and plan.Y.cols==2 and plan.scalar_dark==7
assert not plan.needed and a.finish(plan)==(m,W_equal)

# A second design really needs the trace row to save the selected pair.
m=(1,1,1,1,1)
T=((0,1),(0,2),(1,3),(2,4))
W={(0,1):1,(0,2):1,(1,2):3,(3,4):4,(1,3):5,(1,4):5,(2,3):5,(2,4):5}
base,s=curves(m,W,T)
plan=a.prepare(z,base,T,s)
assert plan.dark_den.as_expr()==z*z+35*z+306
assert sp.Matrix(plan.rows[:-1]).rank()==2 and sp.Matrix(plan.rows).rank()==3
assert not plan.needed and a.finish(plan)==(m,W)

# Two complete K5 networks with every one-edge experiment identical (the
# extra level is also checked separately, not only the plan's initial levels).
m=(1,1,1,1,1)
T=((0,1),(0,2),(0,3),(0,4))
W0={(0,1):1,(0,2):1,(0,3):2,(0,4):2,(1,2):3,(3,4):4}
graphs=[]
for sign in (1,-1):
    W={**W0,(1,3):5-sign,(2,4):5-sign,(1,4):5+sign,(2,3):5+sign}
    graphs.append(W)
observed=[curves(m,W,T) for W in graphs]
assert observed[0]==observed[1]
assert all(b(m,increase(graphs[0],e,5))==b(m,increase(graphs[1],e,5)) for e in T)
base,s=observed[0]
try:
    a.prepare(z,base,T,[row[:2] for row in s])
except ValueError as exc:
    assert "full degree" in str(exc)
else:
    raise AssertionError("must not use resonance-cancelled denominator as a characteristic polynomial")
plan=a.prepare(z,base,T,s)
assert plan.U.cols==3 and plan.Y.cols==2
assert plan.dark_den.as_expr()==z*z+37*z+336
assert plan.needed==((0,2),)
js=[joint(m,W,T,plan.needed,s) for W in graphs]
assert js[0]!=js[1]
for W,j in zip(graphs,js):
    assert a.finish(plan,j)==(m,W)
print("PASS #772/A295: n=3 curves, dark-plane zero-pair cases with trace gain, equal single-edge K5 data split by one pair.")
