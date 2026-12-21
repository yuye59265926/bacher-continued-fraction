"""Author replay #762, SymPy plus adjacent A285, no old tools."""
from fractions import Fraction as F
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
from sys import modules
import sympy as S

if "a285" in modules:
    T=modules["a285"]
else:
    q=spec_from_file_location("a285",Path(__file__).with_name("t-tool-2026-two-root-hidden-forest.py"))
    T=module_from_spec(q)
    modules["a285"]=T
    q.loader.exec_module(T)


def mat(m,E):
    n=len(m)
    A=S.zeros(n)
    for i,j,w in E:
        a=S.Rational(w/m[i])
        b=S.Rational(w/m[j])
        A[i,i]+=a
        A[i,j]-=a
        A[j,j]+=b
        A[j,i]-=b
    return A


def response(m,E,probes):
    a=(T.z*S.eye(len(m))+mat(m,E)).inv()
    return tuple(S.cancel(a[i,j]) for i in probes for j in probes)


def truth():
    # 0--1--2--3--4--5 with one hidden path 2--6--7.
    m=tuple(map(F,(2,3,1,5,7,4,6,2)))
    E=tuple((a,b,F(w)) for a,b,w in
            ((0,1,3),(1,2,4),(2,3,7),(3,4,2),(4,5,8),(2,6,11),(6,7,5)))
    R=response(m,E,(0,5))
    c=T.path_core(R[0],R[3],2,3)
    D,Q=T.assemble(c,((c.residual,2),))
    ans=T.physical(D,Q,base=0,mass=m[0])
    assert ans==(m,E)
    try:
        T.path_core(R[0],R[3],1,4)
    except ValueError:
        pass
    else:
        raise AssertionError("wrong prescribed junction was not rejected")
    return c.center,len(D)


def hidden():
    z=T.z
    terms=1/(z+1),2/(z+2),3/(z+4)
    C=T.Core(tuple(map(S.Rational,(3,F(19,4),5))),tuple(map(S.Rational,(3,5))),1,sum(terms))
    assert T.forest_count(((),((),)))==3
    R=core_m=None
    hidden_m=[]
    for i in range(3):
        D,E=T.assemble(C,((terms[i],1),(sum(terms[j] for j in range(3) if j!=i),2)))
        m,w=T.physical(D,E)
        assert sum(m)>0 and len(m)==6
        R0=response(m,w,(0,1,2))
        if R is None:
            R=R0
            core_m=m[:3]
        else:
            assert all(S.cancel(x-y)==0 for x,y in zip(R,R0))
            assert m[:3]==core_m
        G=T.path_core(R0[0],R0[8],1,1)
        assert S.cancel(G.residual-C.residual)==0
        assert G.diagonals==C.diagonals and G.squares==C.squares
        # Both original endpoint diagonals have all six visible modes.
        assert all(S.Poly(S.fraction(R0[j])[1],z).degree()==6 for j in (0,8))
        hidden_m.append(m[3])
    assert hidden_m==[F(3),F(3,2),F(9,16)]
    return hidden_m


if __name__=="__main__":
    print("PASS two-end exact physical recovery and wrong-position control:",truth(),flush=True)
    print("PASS three labelled nonisomorphic completions, identical full core data:",hidden(),flush=True)
