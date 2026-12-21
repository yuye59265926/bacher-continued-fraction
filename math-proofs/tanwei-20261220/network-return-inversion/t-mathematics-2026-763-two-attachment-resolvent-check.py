"""Author replay #763. Requires SymPy and adjacent A286 only."""
from fractions import Fraction as F
from importlib.util import module_from_spec,spec_from_file_location
from pathlib import Path
from sys import modules
import sympy as S

if 'a286' in modules:
    T=modules['a286']
else:
    q=spec_from_file_location('a286',Path(__file__).with_name('t-tool-2026-two-attachment-resolvent.py'))
    T=module_from_spec(q)
    modules['a286']=T
    q.loader.exec_module(T)


def mat(m,E):
    A=S.zeros(len(m))
    for i,j,w in E:
        x=S.Rational(F(w)/F(m[i]))
        y=S.Rational(F(w)/F(m[j]))
        A[i,i]+=x
        A[i,j]-=x
        A[j,j]+=y
        A[j,i]-=y
    return A


def response(m,E,probes):
    N=(T.z*S.eye(len(m))+mat(m,E)).inv()
    a,b=probes
    return S.cancel(N[a,a]),S.cancel(N[b,b]),S.cancel(S.Rational(F(m[a])/F(m[b]))*N[a,b]**2)


def truth(l,s,r):
    # Two single-leaf tails and all positive rational weights/vertex masses.
    d=l+s+1+r
    n=d+3
    # For s=0, an exact pole cancels from the left diagonal only.
    mass=(1,2,3,5,7,11) if s==0 else (11,13,17,19,23,29,31,37,41,43)
    M=tuple(map(F,mass[:n]))
    W=(2,3,5,7,11,17,19,23,29,31)
    E=tuple((i,i+1,F(W[i])) for i in range(d))+((l,d+1,F(W[d])),(l+s+1,d+2,F(W[d+1])))
    Ga,Gb,X=response(M,E,(0,d))
    if s==0:
        assert T._nf(Ga)[1].degree()==n-1 and T._nf(Gb)[1].degree()==n
    P=T._nf(Gb)[1] if s==0 else T._nf(Ga)[1]
    C=mat(M,E)
    for v,G in ((0,Ga),(d,Gb)):
        q=S.eye(n)[:,v]
        a=[q[v]]
        for j in range(n-1):
            q=-C*q
            a.append(q[v])
        assert T.diagonal_from_common_jets(P.as_expr(),a)==G
    assert T.cross_square(Ga,Gb,n,d)==X
    c=T.separate(Ga,Gb,n,l,s,r)
    D,Q=T.complete_tails(c,(1,1))
    assert T.relative_physical(D,Q,root_mass=M[0])==(M,E)
    return n,d


def overlap():
    D=(6,1,11,1,1)
    E1=((0,1,1),(1,2,4),(0,3,3),(2,4,5))
    E2=((0,1,2),(1,2,2),(0,3,2),(2,4,7))
    m1,w1=T.relative_physical(D,E1)
    m2,w2=T.relative_physical(D,E2)
    assert m1!=m2 and sum(m1)==sum(m2)==19
    a=response(m1,w1,(0,2))
    b=response(m2,w2,(0,2))
    assert a==b
    try:
        T.separate_with_square(*a,0,1,0)
    except ValueError as e:
        assert 'saturation' in str(e)
    else:
        raise AssertionError("overlapping residue incorrectly accepted")
    return m1,m2


if __name__=="__main__":
    print("PASS exact two-diagonal recovery for adjacent and separated attachments:",
          tuple(truth(*v) for v in ((1,0,1),(1,1,1),(1,2,1))),flush=True)
    print("PASS exact overlap collision, even with cross observations:",overlap(),flush=True)
