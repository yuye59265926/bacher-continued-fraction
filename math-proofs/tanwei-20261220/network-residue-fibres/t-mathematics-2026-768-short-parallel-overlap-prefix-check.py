"""#768 author replay: exact allocation, physical weights, and dense resolvents."""
from fractions import Fraction as F
import importlib.util
from pathlib import Path
from itertools import product
import sys
import sympy as sp


def load():
    if "a291" in sys.modules:
        return sys.modules["a291"]
    path=Path(__file__).with_name("t-tool-2026-short-parallel-overlap-prefix.py")
    spec=importlib.util.spec_from_file_location("a291",path)
    mod=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=mod
    spec.loader.exec_module(mod)
    return mod


a=load()
z=sp.Symbol("z",positive=True)
Q=sp.Rational


def equal(A,B):
    return (A-B).applyfunc(sp.simplify)==sp.zeros(*A.shape)


def materialize(plan,choice=0):
    x={}
    for i,s in enumerate(plan.splits):
        A=Q(s.A)
        weights=list(map(Q,s.magnitudes))
        H=sum(weights)
        if s.polynomial is None:
            l=[A*q/H for q in weights]
        else:
            B,c,d=map(Q,s.polynomial)
            f=sp.sqrt(c*c-4*B*d)
            X=sp.simplify((-c + (-1)**choice*f)/(2*B))
            l=[X]+[(A-X)*q/(H-weights[0]) for q in weights[1:]]
        rr=[sp.simplify(q*q/u) for q,u in zip(weights,l)]
        assert all(u>0 for u in l)
        assert sp.simplify(sum(l)-A)==0 and sp.simplify(sum(rr)-Q(s.B))==0
        x.update({(i,k):(sp.simplify(u),v) for k,u,v in zip(s.slots,l,rr)})
    blocks=[]
    for j,p in enumerate(plan.paths):
        i=p.low
        l=Q(plan.poles[i])
        m,n=x[i,j]
        if p.high is None:
            blocks.append((sp.Matrix([[l]]),sp.sqrt(m),sp.sqrt(n)))
            continue
        k=p.high
        r=Q(plan.poles[k])
        M,N=x[k,j]
        d=(l*m+r*M)/(m+M)
        g=sp.sqrt((d-l)*(r-d))
        beta,gamma=sp.sqrt(m+M),sp.sqrt(n+N)
        assert sp.simplify(beta*g*gamma)==Q(p.magnitude)*(r-l)
        blocks.append((sp.Matrix([[d,-g],[-g,l+r-d]]),beta,gamma))
    return blocks


def network(poles,rows,high,blocks):
    D=sp.Matrix([[Q(high[0]),-Q(high[2])],[-Q(high[2]),Q(high[1])]])
    T=sum((sp.Matrix([[Q(A),Q(C)],[Q(C),Q(B)]])/(z+Q(l))
           for l,(A,B,C) in zip(poles,rows)),sp.zeros(2))
    K=z*sp.eye(2)+D-T
    K0=K.subs(z,0)
    assert K0[0,0]>0 and K0[0,1]<0 and K0.det()==0
    p=2+sum(J.rows for J,_,_ in blocks)
    S=sp.zeros(p)
    S[:2,:2]=D
    h=sp.zeros(p,1)
    h[:2,0]=sp.Matrix([1,-K0[0,0]/K0[0,1]])
    k=2
    for J,b,g in blocks:
        t=J.rows
        V=sp.zeros(t,2)
        V[0,0],V[-1,1]=b,g
        S[k:k+t,k:k+t]=J
        S[k:k+t,:2]=-V
        S[:2,k:k+t]=-V.T
        h[k:k+t,0]=(J.inv()*V*h[:2,0]).applyfunc(sp.simplify)
        assert J[0,0]>0 and sp.simplify(J.det())>0
        k+=t
    assert all(t>0 for t in h)
    assert equal(S*h,sp.zeros(p,1))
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
    return S,K


def expect_failure(call):
    try:
        call()
    except ValueError:
        return
    raise AssertionError("wanted explicit infeasibility")


po=(1,2,3)
for md,res in [((2,2,0),1),((3,F(3,2),0),2),((1,1,0),0)]:
    r=((1,1,1),md,(1,1,-1))
    k,plan=a.fixed_two_three_poles(po,r)
    assert k==res
    if not res:
        freer=a.synthesize(po,r)
        assert len(freer.paths)>2
        network(po,r,freer.high,materialize(freer))
        continue
    assert len(plan.paths)==2
    data=[network(po,r,plan.high,materialize(plan,choice=i)) for i in range(k)]
    assert all(S.rows==6 for S,K in data)
    if k==2:
        assert not equal(data[0][0],data[1][0]) and equal(data[0][1],data[1][1])

# A free-count exact rational instance exercising an inserted zero pole.
po4=(1,2,3,4)
r4=((2,2,2),(2,F(50,19),0),(1,1,-1),(1,1,-1))
plan=a.synthesize(po4,r4,direct=F(1,2))
S,K=network(po4,r4,plan.high,materialize(plan))
assert len(plan.paths)==4 and S.rows==10

bad=tuple((1,1,c) for c in (1,-1,0,1,-1))
expect_failure(lambda:a.synthesize(range(1,6),bad))
expect_failure(lambda:a.synthesize((1,2),((1,1,-1),(1,1,1))))
expect_failure(lambda:a.synthesize(po,((1,1,1),(2,2,0),(1,1,-1)),high_diag=(4,4)))

mix=((1,1,1),(2,2,0))
expect_failure(lambda:a.synthesize((1,2),mix))
plan=a.synthesize((1,2),mix,allow_one=True)
assert any(e.high is None for e in plan.paths)
assert all(s.A*s.B>=sum(s.magnitudes)**2 for s in plan.splits)
# Independent two-channel physical realization of the same function:
S,K=network((1,2),mix,plan.high,[(sp.Matrix([[Q(3,2),-Q(1,2)],[-Q(1,2),Q(3,2)]]),
                                  sp.sqrt(2),sp.sqrt(2)),(sp.Matrix([[2]]),1,1)])
assert S.rows==5
# Exhaustive tiny routing guard (no matrix fitting in this part).
count=0
for cs in product((-1,0,1),repeat=5):
    prefix=[0]
    for c in cs:
        prefix.append(prefix[-1]+c)
    for mixed in (False,True):
        ok=min(prefix)>=0 and (mixed or prefix[-1]==0)
        ok=ok and all(x or prefix[i]>0 for i,x in enumerate(cs))
        try:
            plan=a.synthesize(range(1,6),[(abs(c)+1,abs(c)+1,c) for c in cs],allow_one=mixed)
        except ValueError:
            assert not ok
        else:
            assert ok and len(plan.paths)<=(10 if prefix[-1] else 8)
            assert all(s.A*s.B>=sum(s.magnitudes)**2 for s in plan.splits)
        count+=1
assert count==486
print("PASS #768/A291: exact fixed overlap 1/2/0, real extra routes, zero-cut failure, mixed one/two; 486 prefixes.")
