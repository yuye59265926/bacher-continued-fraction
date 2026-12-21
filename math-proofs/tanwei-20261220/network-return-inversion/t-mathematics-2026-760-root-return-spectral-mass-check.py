"""Author replay #760, SymPy plus adjacent A283."""
from fractions import Fraction as F
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
from sys import modules
import sympy as S

if 'a283' in modules:
    T=modules['a283']
else:
    q=spec_from_file_location('a283',Path(__file__).with_name('t-tool-2026-root-return-spectral-mass.py'))
    T=module_from_spec(q)
    modules['a283']=T
    q.loader.exec_module(T)


def moments(t,K):
    """Independent closed-walk derivatives on the labelled expanded tree."""
    E=[]
    pos=1
    def go(a,t):
        nonlocal pos
        for w,C in t:
            b=pos
            pos+=1
            E.append((a,b,w))
            go(b,C)
    go(0,t)
    G=[[F(0) for b in range(pos)] for a in range(pos)]
    for a,b,w in E:
        G[a][a]-=w
        G[b][b]-=w
        G[a][b]+=w
        G[b][a]+=w
    x=[F(i==0) for i in range(pos)]
    out=[x[0]]
    for j in range(K):
        x=[sum(a*b for a,b in zip(row,x)) for row in G]
        out.append(x[0])
    return tuple(out)


def positive():
    examples=(
        ((2,()),(3,((5,()),)),(7,((2,()),(11,())))),
        ((F(3,2),((F(7,3),()),(F(2,5),()))),(F(5,4),((F(3,7),((F(4,3),()),)),))),
        ((5,((2,((3,()),(7,()))),(11,()))),),
    )
    sizes=[]
    for t in map(T.canonical,examples):
        n=T.size(t)
        G=T.forward(t)
        assert T.certify_mass_separation(t)
        assert T.from_jets(n,moments(t,2*n-3))==G
        assert T.recover_rational(G)==(t,)
        sizes.append(n)
    return sizes


def negative():
    a,b=T.invisible_pair()
    assert T.size(a)==T.size(b)==31
    assert sorted(T.size(t) for w,t in a)==[6,12,12]
    assert sorted(T.size(t) for w,t in b)==[10,10,10]
    G=(T.z*T.z+7*T.z+1)/(T.z**3+16*T.z*T.z+31*T.z)
    assert S.cancel(T.forward(a)-G)==S.cancel(T.forward(b)-G)==0
    assert moments(a,15)==moments(b,15)
    assert not T.certify_mass_separation(a)
    try:
        T.recover_rational(T.forward(a))
    except ValueError as e:
        assert 'hidden' in str(e)
    else:
        raise AssertionError("three visible poles accepted as cyclic")
    return G


if __name__=="__main__":
    print("PASS real-competitor interval separation, independent finite jets, rational inverse:",positive(),flush=True)
    print("PASS exact nonisomorphic same-return 31-point counterexample:",negative(),flush=True)
