"""#769 author replay. SymPy independently realizes and inverts physical networks."""
from fractions import Fraction as F
from itertools import product
import importlib.util
from pathlib import Path
import sys
import sympy as sp


def load():
    if "a292" in sys.modules:
        return sys.modules["a292"]
    path=Path(__file__).with_name("t-tool-2026-three-interior-convex-potential.py")
    spec=importlib.util.spec_from_file_location("a292",path)
    mod=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=mod
    spec.loader.exec_module(mod)
    return mod


a=load()
z=sp.Symbol("z",positive=True)
Q=sp.Rational


def equal(A,B):
    return (A-B).applyfunc(sp.simplify)==sp.zeros(*A.shape)


def materialize(plan):
    x={}
    for i,s in enumerate(plan.splits):
        A=Q(s.A)
        q=list(map(Q,s.magnitudes))
        H=sum(q)
        if s.polynomial is None:
            weights=[A*v/H for v in q]
        else:
            B,c,d=map(Q,s.polynomial)
            v=sp.simplify((-c-sp.sqrt(c*c-4*B*d))/(2*B))
            weights=[v]+[v0*(A-v)/(H-q[0]) for v0 in q[1:]]
        x.update({(i,j):v for j,v in zip(s.slots,weights)})
    blocks=[]
    for j,t in enumerate(plan.channels):
        l,m,r=[Q(plan.poles[i]) for i in t.indices]
        vals=[x[i,j] for i in t.indices]
        b=sp.sqrt(sum(vals))
        D=sp.diag(l,m,r)
        e=sp.Matrix([sp.sqrt(v)/b for v in vals])
        U=sp.Matrix.hstack(*[(-1)**i*u for i,u in enumerate(
            sp.GramSchmidt([e,D*e,D**2*e],orthonormal=True))])
        J=(U.T*D*U).applyfunc(sp.simplify)
        assert J[0,2]==J[2,0]==0 and J[0,1]<0 and J[1,2]<0
        n=Q(t.middle_mass)*(m-l)*(r-m)
        g=sp.simplify(n/(b*J[0,1]*J[1,2]))
        assert g>0
        blocks.append((J,b,g))
    return blocks


def static(poles,rows):
    cross=sum(Q(C)/l for l,(A,B,C) in zip(poles,rows))
    return tuple(sum(Q(R[i])/l for l,R in zip(poles,rows))+cross for i in (0,1))+(0,)


def check(poles,rows,high,blocks):
    D=sp.Matrix([[Q(high[0]),-Q(high[2])],[-Q(high[2]),Q(high[1])]])
    R=sum((sp.Matrix([[Q(A),Q(C)],[Q(C),Q(B)]])/(z+Q(l))
           for l,(A,B,C) in zip(poles,rows)),sp.zeros(2))
    K=z*sp.eye(2)+D-R
    K0=K.subs(z,0)
    assert K0[0,0]>0 and K0[0,1]<0 and K0.det()==0
    p=2+sum(J.rows for J,_,_ in blocks)
    S=sp.zeros(p)
    S[:2,:2]=D
    h=sp.zeros(p,1)
    h[:2,0]=sp.Matrix([1,-K0[0,0]/K0[0,1]])
    k=2
    for J,b,g in blocks:
        assert J.is_positive_definite
        t=J.rows
        V=sp.zeros(t,2)
        V[0,0],V[-1,1]=b,g
        S[k:k+t,k:k+t]=J
        S[k:k+t,:2]=-V
        S[:2,k:k+t]=-V.T
        h[k:k+t,0]=(J.inv()*V*h[:2,0]).applyfunc(sp.simplify)
        k+=t
    assert all(t>0 for t in h) and equal(S*h,sp.zeros(p,1))
    H=sp.diag(*h)
    Hi=sp.diag(*[1/t for t in h])
    W=sp.zeros(p)
    for i in range(p):
        for j in range(i):
            W[i,j]=W[j,i]=sp.simplify(-S[i,j]*h[i]*h[j])
            assert W[i,j]>=0
    L=sp.diag(*[sum(W.row(i)) for i in range(p)])-W
    assert equal(S,Hi*L*Hi)
    B=(Hi*S*H).applyfunc(sp.simplify)
    assert all(x.is_Rational for x in B)
    G=(z*sp.eye(p)+B).inv(method="DM")[:2,:2]
    assert equal(G.inv(method="DM"),K)
    return p


def expect_reject(f):
    try:
        f()
    except ValueError:
        return
    raise AssertionError("wanted explicit infeasibility")


# Left insertion, and mirror for the right-insertion branch.
r=((1,1,1),(F(3,2),F(3,2),0),(3,3,-3),(2,2,2))
for rows in (r,tuple(reversed(r))):
    plan=a.synthesize((1,2,3,4),rows)
    assert len(plan.channels)==3
    assert check((1,2,3,4),rows,plan.high,materialize(plan))==11
r=((3,F(3,8),1),(2,2,-2),(1,1,1))
plan=a.synthesize((1,2,3),r)
assert len(plan.channels)==2 and plan.splits[0].polynomial is not None
assert check((1,2,3),r,plan.high,materialize(plan))==8
C=(1,-2,1,0,1,-2,1)
r=tuple((max(1,abs(c)),max(1,abs(c)),c) for c in C)
expect_reject(lambda:a.synthesize(range(1,8),r))

# Four-interior capacity obstruction and independently realized true boundary.
C=(1,-3,3,0,-3,3,-1)
lo=tuple((max(1,abs(c)),max(1,abs(c)),c) for c in C)
hi=list(lo)
hi[3]=(2,2,0)
bad=a.quartic_zero_cut(range(1,8),lo,3)
ok=a.quartic_zero_cut(range(1,8),hi,3)
assert (bad.needed,bad.available_squared,bad.passes_necessary)==(2,1,False)
assert (ok.needed,ok.available_squared,ok.passes_necessary)==(2,4,True)
J=Q(5,2)*sp.eye(4)
for i,v in enumerate((sp.sqrt(3)/2,1,sp.sqrt(3)/2)):
    J[i,i+1]=J[i+1,i]=-v
B=[(J,sp.sqrt(8),sp.sqrt(8)),(J+3*sp.eye(4),sp.sqrt(8),sp.sqrt(8))]
assert check(range(1,8),hi,static(range(1,8),hi),B)==10

# Exhaustive small integer moment tables, exact independent prefix checks.
checked=feasible=0
p=tuple(range(1,7))
for C in product((-2,-1,0,1,2),repeat=len(p)):
    if sum(C) or sum(i*c for i,c in zip(p,C)):
        continue
    phi=[sum(c*max(x-y,0) for c,y in zip(C,p)) for x in p]
    yes=all(v>=0 and (c or v>0) for v,c in zip(phi,C))
    r=tuple((abs(c)+1,abs(c)+1,c) for c in C)
    try:
        plan=a.synthesize(p,r)
    except ValueError:
        assert not yes
    else:
        assert yes and len(plan.channels)<=2*len(p)-2
        for P,R in zip(plan.splits,r):
            assert sum(P.magnitudes)**2<=R[0]*R[1]
        feasible+=1
    checked+=1
assert feasible>0 and checked>100
print(f"PASS #769/A292: true 11-point inserts, 8-point duplicate, quartic 10-point cut; {checked} exact tables ({feasible} realizable).")
