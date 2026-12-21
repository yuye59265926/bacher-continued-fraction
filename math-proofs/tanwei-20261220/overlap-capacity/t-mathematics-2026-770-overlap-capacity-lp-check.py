"""#770 author replay: exact certificates and independently inverted networks."""
from fractions import Fraction as F
import importlib.util
from pathlib import Path
import sys
import sympy as sp


def load():
    if "a293" in sys.modules:
        return sys.modules["a293"]
    path=Path(__file__).with_name("t-tool-2026-overlap-capacity-lp.py")
    spec=importlib.util.spec_from_file_location("a293",path)
    mod=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=mod
    spec.loader.exec_module(mod)
    return mod


a=load()
z=sp.Symbol("z",positive=True)
Q=sp.Rational


def equal(A,B):
    return (A-B).applyfunc(sp.simplify)==sp.zeros(*A.shape)


def materialize(fam,real):
    x={}
    for i,s in enumerate(real.splits):
        w=list(map(Q,s.q))
        A=Q(s.A)
        if s.quadratic:
            B,c,d=map(Q,s.quadratic)
            u=sp.simplify((-c-sp.sqrt(c*c-4*B*d))/(2*B))
            left=[u]+[(A-u)*v/(sum(w)-w[0]) for v in w[1:]]
        else:
            left=[A*v/sum(w) for v in w]
        x.update({(i,j):v for j,v in zip(s.slots,left)})
    blocks=[]
    for j,(I,num) in enumerate(real.paths):
        D=sp.diag(*(Q(fam.poles[i]) for i in I))
        masses=[x[i,j] for i in I]
        beta=sp.sqrt(sum(masses))
        u=sp.Matrix([sp.sqrt(v)/beta for v in masses])
        Z=sp.Matrix.hstack(*[(-1)**i*v for i,v in enumerate(
            sp.GramSchmidt([D**k*u for k in range(len(I))],orthonormal=True))])
        J=(Z.T*D*Z).applyfunc(sp.simplify)
        for i in range(len(I)):
            for k in range(i+1,len(I)):
                if k==i+1:
                    assert J[i,k]<0
                else:
                    assert J[i,k]==0
        g=sp.simplify(Q(num)/(beta*sp.prod(-J[i,i+1] for i in range(len(I)-1))))
        assert g>0
        blocks.append((J,beta,g))
    return blocks


def check(fam,rows,real):
    blocks=materialize(fam,real)
    D=sp.Matrix([[Q(real.high[0]),-Q(real.high[2])],[-Q(real.high[2]),Q(real.high[1])]])
    T=sum((sp.Matrix([[Q(A),Q(C)],[Q(C),Q(B)]])/(z+Q(l))
           for l,(A,B,C) in zip(fam.poles,rows)),sp.zeros(2))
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


def rejects(fn):
    try:
        fn()
    except ValueError:
        return
    raise AssertionError("expected exact rejection")


# Positive potential at all interior positions; exact central threshold.
fam=a.family(range(1,8),lengths=(4,))
C=(1,-3,F(13,4),0,F(-9,2),5,F(-7,4))
phi=tuple(sum(c*max(x-y,0)**2 for c,y in zip(C,fam.poles)) for x in fam.poles)
assert all(x>0 for x in phi[1:-1]) and phi[3]==F(1,4)
cut=a.quartic_cut(fam.poles,C,3)
assert (cut.kappa,cut.psi,cut.lower_throughput)==(2,F(1,4),2)
good=tuple((abs(c) or F(2),abs(c) or F(2),c) for c in C)
bad=list(good)
bad[3]=(F(3,2),F(3,2),0)
cert=a.dual(fam,bad,cut.x,cut.y)
assert (cert.kind,cert.objective_upper)==("capacity",F(-1,2))
irr=list(good)
irr[3]=(2,1,0)
assert a.dual(fam,irr,cut.x,cut.y,upper=[A for A,B,C in bad])==cert
co={(0,1,2,3):6,(3,4,5,6):6,(2,4,5,6):6}
positive=a.primal(fam,good,co)
assert positive.throughput[3]==2 and check(fam,good,positive)==14
rejects(lambda:a.primal(fam,bad,co))

# Check LP matrix shape and exact feasible eta=1, optimum by first pole cap.
lp=a.activation_lp(fam,C,tuple(R[0] for R in good))
sol=tuple(map(F,[co.get(J,0) for J in fam.templates]))+(F(1),)
dot=lambda x,y:sum(u*v for u,v in zip(x,y))
assert dot(lp.objective,sol)==-1 and len(lp.A_ub)==14
assert all(dot(row,sol)<=b for row,b in zip(lp.A_ub,lp.b_ub))
assert all(dot(row,sol)==b for row,b in zip(lp.A_eq,lp.b_eq))

# A true weak representation but no positive activation, second dual type.
f2=a.family(range(1,6),lengths=(2,))
C2=(1,-1,0,1,-1)
d2=tuple((1,1,c) for c in C2)
l2=a.activation_lp(f2,C2,(1,)*5)
level=tuple(F(int(J in ((0,1),(3,4)))) for J in f2.templates)+(F(0),)
assert all(dot(row,level)==b for row,b in zip(l2.A_eq,l2.b_eq))
assert all(dot(row,level)<=b for row,b in zip(l2.A_ub,l2.b_ub))
ver=a.dual(f2,d2,(2,2,1,0,0),(0,)*5,(0,0,1,0,0))
assert (ver.kind,ver.objective_upper)==("activation",0)

# Additional mixed sizes 1/2/3 undergo true reconstruction, no hidden solver.
mixed=a.family((1,2,3,4),lengths=(1,2,3))
r=((3,3,3),(3,3,-1),(1,1,1),(1,1,-1))
m=a.primal(mixed,r,{(0,):2,(1,3):2,(0,1,2):2},direct=F(1,2))
assert check(mixed,r,m)==8
rejects(lambda:a.primal(mixed,r,{(0,):2,(1,3):2,(0,1,2):2},high_diag=(3,4)))
print("PASS #770/A293: 35 four-point inequalities, 14-point exact network, two certificate types, mixed lengths.")
