"""#771 author replay with SymPy: synthesize only calibrated root data."""
from itertools import combinations
import importlib.util
from pathlib import Path
import sys
import sympy as sp


def load():
    if "a294" in sys.modules:
        return sys.modules["a294"]
    path=Path(__file__).with_name("t-tool-2026-active-single-return-bfs.py")
    spec=importlib.util.spec_from_file_location("a294",path)
    mod=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=mod
    spec.loader.exec_module(mod)
    return mod


a=load()
z=sp.Symbol("z",positive=True)
Q=sp.Rational


def shifted(W,i,j,d):
    out=dict(W)
    uv=tuple(sorted((i,j)))
    out[uv]+=d
    return out


def pencil(m,w):
    L=sp.zeros(len(m))
    for (u,v),x in w.items():
        L[u,u]+=x
        L[v,v]+=x
        L[u,v]-=x
        L[v,u]-=x
    return z*sp.diag(*m)+L


def reading(m,w,root=0):
    P=pencil(m,w)
    # A single cofactor of the actual physical generator, not the inverse
    # algorithm's rank-one or rank-two formulas.
    return sp.cancel(m[root]*P.minor_submatrix(root,root).det(method="domain-ge")/
                     P.det(method="domain-ge"))


def data(m,w,tree,knobs=None,root=0,two=False):
    knobs=knobs or [(1,2)]*len(tree)
    w={tuple(sorted((u,v))):Q(k) for (u,v),k in w.items()}
    out=[]
    for (u,v),(d1,d2) in zip(tree,knobs):
        out.append((d1,reading(m,shifted(w,u,v,d1),root),
                    d2,reading(m,shifted(w,u,v,d2),root)))
    pair={}
    for i,j in combinations(range(len(tree)),2):
        u,v=tree[i]; x,y=tree[j]
        t=shifted(w,u,v,knobs[i][0])
        r1=reading(m,shifted(t,x,y,knobs[j][0]),root)
        pair[i,j]=(r1,reading(m,shifted(t,x,y,knobs[j][1]),root)) if two else r1
    return reading(m,w,root),tuple(out),pair


# The hidden-to-the-inversion non-tree edges 1-2 and 2-3 are recovered.
m=(2,3,5,7,11)
T=((0,1),(0,2),(1,3),(3,4))
W={**dict(zip(T,(2,3,5,7))),(1,2):11,(2,3):13}
b,s,p=data(m,W,T)
assert 1+len(s)*2+len(p)==15
R=a.recover(z,b,T,s,p)
assert R.masses==m and R.weights==W and R.depth==(0,1,1,2,3)
assert R.diagnostics[0,1][0:2]==(0,0)
assert R.diagnostics[0,1][2]>0
assert R.diagnostics[1,2][0:2]==(1,0)   # different levels; disjoint
assert R.diagnostics[0,2][0:2]==(1,-Q(1,3))   # neighboring controlled edges
assert R.diagnostics[1,3][0:2]==(2,-Q(13,35))  # hidden cross-edge contribution
G=pencil(m,W).inv(method="DM")
for (i,j),value in R.q.items():
    u,v=T[i]; x,y=T[j]
    assert sp.cancel(value-(G[u,x]-G[u,y]-G[v,x]+G[v,y]))==0

# Same baseline even when one case has repeated nonzero full-network spectrum.
T2=((0,1),(0,2))
W1={(0,1):1,(0,2):1,(1,2):1}
W2={(0,1):1,(0,2):1,(1,2):4}
v=[]
for W in (W1,W2):
    b,s,p=data((1,1,1),W,T2,knobs=((Q(1,2),2),(1,3)))
    v.append(b)
    R=a.recover(z,b,T2,s,p)
    assert R.weights==W and R.masses==(1,1,1)
assert v[0]==v[1]==(z+1)/(z**2+3*z)

# A non-BFS controlled edge is exactly silent under both single shifts.
T3=((0,1),(1,2))
b,s,p=data((1,1,1),W2,T3)
assert s[1][1]==s[1][3]==b
try:
    a.recover(z,b,T3,s,p)
except ValueError as exc:
    assert "visibility" in str(exc)
else:
    raise AssertionError("must not silently claim the non-BFS single update is visible")

# Non-BFS control but visible at baseline: root-edge shift may even
# temporarily create symmetry, making both follow-up probes silent.
for w02 in (2,3):
    W={(0,1):1,(0,2):w02,(1,2):4}
    b,s,p=data((1,1,1),W,T3,two=True)
    assert s[1][1]!=b
    follow1,follow2=p[0,1]
    assert (follow1==follow2==s[0][1])==(w02==2)
    R=a.recover_visible(z,b,T3,s,p)
    assert R.weights==W and R.masses==(1,1,1)
    assert R.diagnostics=={0:1,1:-1}

# Exact invalid-square input regressions.
for expr in (z+1,2/(z+1)**2,-1/(z+1)**2):
    try:
        a.positive_rational_root(expr,z)
    except ValueError:
        pass
    else:
        raise AssertionError("expected rejection of a nonsquare over Q(z)")
print("PASS #771/A294: 15 calibrated curves, all branch cases, two passively identical triangles, and visible/nonvisible non-BFS cases.")
