"""#767 author replay. SymPy independent physical realization and response."""
from fractions import Fraction as F
from itertools import combinations, permutations
import importlib.util
from pathlib import Path
import sys
import sympy as sp


def load():
    if "a290" in sys.modules:
        return sys.modules["a290"]
    path=Path(__file__).with_name("t-tool-2026-parallel-corridor-poles.py")
    spec=importlib.util.spec_from_file_location("a290",path)
    mod=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=mod
    spec.loader.exec_module(mod)
    return mod


a=load()
z=sp.Symbol("z",positive=True)
Q=sp.Rational


def same(A,B):
    return (A-B).applyfunc(sp.simplify)==sp.zeros(*A.shape)


def jacobi(spectrum):
    k=len(spectrum)
    D=sp.diag(*spectrum)
    v=sp.ones(k,1)/sp.sqrt(k)
    columns=sp.GramSchmidt([D**j*v for j in range(k)],orthonormal=True)
    U=sp.Matrix.hstack(*[(-1)**i*b for i,b in enumerate(columns)])
    J=(U.T*D*U).applyfunc(sp.simplify)
    for i in range(k):
        for j in range(i+1,k):
            if i+1==j:
                assert J[i,j]<0
            else:
                assert J[i,j]==0
    return J


def corridor(spectrum,num,left=1):
    J=jacobi(spectrum)
    if isinstance(left,int):
        left=sp.Integer(left)
    right=num/(left*sp.prod(-J[i,i+1] for i in range(J.rows-1)))
    return (0,1),J,(left,sp.simplify(right))


def tail(port,pole,beta):
    return (port,),sp.Matrix([[pole]]),(beta,)


def build(specs):
    k=2+sum(J.rows for _,J,_ in specs)
    S=sp.zeros(k)
    h=sp.ones(k,1)
    pos=2
    for uv,J,beta in specs:
        t=J.rows
        V=sp.zeros(t,2)
        for row,u,b in zip((0,t-1),uv,beta):
            V[row,u]=b
        y=(J.inv()*V*sp.ones(2,1)).applyfunc(sp.simplify)
        assert J.is_positive_definite and all(b>0 for b in y)
        h[pos:pos+t,0]=y
        S[pos:pos+t,pos:pos+t]=J
        S[pos:pos+t,:2]=-V
        S[:2,pos:pos+t]=-V.T
        for i,v in enumerate(V.T*y):
            S[i,i]+=v
        pos+=t
    assert same(S*h,sp.zeros(k,1))
    W=sp.zeros(k)
    edges=0
    for i in range(k):
        for j in range(i):
            W[i,j]=W[j,i]=sp.simplify(-S[i,j]*h[i]*h[j])
            assert W[i,j]>=0
            edges+=bool(W[i,j])
    H=sp.diag(*h)
    Hinv=sp.diag(*[1/x for x in h])
    L=sp.diag(*[sum(W.row(i)) for i in range(k)])-W
    assert same(S,Hinv*L*Hinv)
    B=(Hinv*S*H).applyfunc(sp.simplify)
    assert all(t.is_Rational for t in B)
    G=(z*sp.eye(k)+B).inv(method="DM")[:2,:2].applyfunc(sp.cancel)
    return S,G,edges


def data(G,poles):
    K=(G.inv(method="DM")).applyfunc(sp.cancel)
    S_B=((K-z*sp.eye(2)).applyfunc(lambda f:sp.limit(f,z,sp.oo)))
    T=z*sp.eye(2)+S_B-K
    residues={}
    recon=sp.zeros(2)
    for l in poles:
        R=T.applyfunc(lambda f:sp.cancel((z+l)*f).subs(z,-l))
        assert R.trace()>0
        recon+=R/(z+l)
        residues[l]=R
    assert same(recon,T)
    cross=tuple(F(str(residues[l][0,1])) for l in poles)
    return S_B,residues,cross


# Unknown number and lengths: exact disjoint pinned spectra, positive certificate.
S,G,_=build([corridor((1,),7),corridor((2,6),12),corridor((3,5,9),2)])
po=(1,2,3,5,6,9)
_,row,r=data(G,po)
assert S.rows==8 and all(R.rank()==1 for R in row.values())
assert r==(7,3,F(1,6),F(-1,4),-3,F(1,12))
groups=a.atomic_certificate(po,r)
assert [(g.eigenvalues,g.numerator) for g in groups]==[((1,),7),((2,6),12),((3,5,9),2)]
assert a.covers(po,r)==a.Covers((groups,),True)

# Two inequivalent genuine disjoint solutions, even with unknown lengths.
seqs=(((1,4),(2,5)),((1,5),(2,4)))
Ws=[build([corridor((lo,hi),hi-lo,sp.sqrt(2)) for lo,hi in pairs]) for pairs in seqs]
assert all(S.rows==6 and ed==6 for S,G,ed in Ws)
assert same(Ws[0][1],Ws[1][1])
po=(1,2,4,5)
_,row,r=data(Ws[0][1],po)
assert r==(1,1,-1,-1) and all(R.rank()==1 and R.trace()==2 for R in row.values())
assert a.atomic_certificate(po,r) is None
c=a.covers(po,r)
assert c.exhausted and {tuple(g.eigenvalues for g in sol) for sol in c.solutions}==set(seqs)
assert a.covers(po,r,limit=1).exhausted is False and a.paired_length_two(po,r).count==2

# True cross cancellation; 5-cycle versus 5-vertex tree, one datum.
S1,G1,edges1=build([corridor((2,),1),corridor((1,2),1,sp.sqrt(2))])
S2,G2,edges2=build([corridor((1,),1),tail(0,2,sp.sqrt(2)),tail(1,2,sp.sqrt(2))])
assert S1.rows==S2.rows==5 and (edges1,edges2)==(5,4) and same(G1,G2)
high,row,r=data(G1,(1,2))
assert high==3*sp.eye(2) and r==(1,0)
assert row[1]==sp.ones(2) and row[2]==2*sp.eye(2)
assert sum(R.rank() for R in row.values())==3 # no invisible hidden eigenvector
try:
    a.covers((1,2),r)
except ValueError:
    pass
else:
    raise AssertionError("zero cross row does not belong to the division model")

# Independent brute checks of the nested-window count for 20 signed orders.
for idx in combinations(range(1,7),3):
    neg=tuple(j for j in range(1,7) if j not in idx)
    truth=sum(all(x<y for x,y in zip(idx,p)) for p in permutations(neg))
    rr=tuple(1 if j in idx else -1 for j in range(1,7))
    out=a.paired_length_two(range(1,7),rr)
    assert out.count==truth
    if truth:
        assert all(g.eigenvalues[0]<g.eigenvalues[1] for g in out.witness)
print("PASS #767/A290: exact 8-point unknown lengths; two disjoint 6-rings; exact 5-cycle/tree cancellation; 20 pairing checks.")
