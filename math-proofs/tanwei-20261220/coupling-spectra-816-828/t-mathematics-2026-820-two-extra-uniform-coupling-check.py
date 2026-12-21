#!/usr/bin/env python3
"""Author cold replay of A343; standard library only."""
from fractions import Fraction as Q
from math import pi,tan,sin,cos
from pathlib import Path
from random import Random
from runpy import run_path

T=run_path(str(Path(__file__).with_name("t-tool-2026-two-extra-uniform-coupling.py")))
table,core,bracket,si=[T[k] for k in ("table","core_class","gap_bracket","sparse_inertia")]
rng=Random(820343)


def dense_cmp(P,t):
    m=len(P)
    A=[[(1-t)*(i==j)-m*m*sum(x*y for x,y in zip(P[i],P[j]))
        for j in range(m)] for i in range(m)]
    S=[[A[i][j]-A[i][-1]-A[-1][j]+A[-1][-1]
        for j in range(m-1)] for i in range(m-1)]
    b=False
    for i in range(m-1):
        z=S[i][i]
        if z<0:
            return -1
        if not z:
            if any(S[i][j] for j in range(i+1,m-1)):
                return -1
            b=True
        else:
            for j in range(i+1,m-1):
                for k in range(j,m-1):
                    S[k][j]=S[j][k]=S[j][k]-S[i][j]*S[i][k]/z
    return 0 if b else 1


def composition(n,k):
    V=[0]+sorted(rng.sample(range(1,n),k-1))+[n]
    return tuple(y-x for x,y in zip(V,V[1:]))


cnt=0
for _ in range(90):
    m=rng.randint(6,27)
    pairs=composition(m-2,4)
    eps=Q(rng.randint(1,24),25)
    P=table(m,eps,pairs)
    assert all(sum(row)==Q(1,m) for row in P)
    assert all(sum(col)==Q(1,m) for col in zip(*P))
    assert sum(x>0 for row in P for x in row)==2*m+2
    ir=list(range(m));jr=list(range(m))
    rng.shuffle(ir);rng.shuffle(jr)
    k,S=core(tuple(tuple(P[i][j] for j in jr) for i in ir))
    assert k=="double_necklace" and len(S)==6
    assert sorted(len(x)-1 for x in S)==[1,1,*sorted(2*t+1 for t in pairs)]
    l,h=bracket(m,eps,pairs,20)
    assert dense_cmp(P,l)>=0 and dense_cmp(P,h)<=0
    cnt+=1

def from_entries(m,weights):
    P=[[Q(0)]*m for _ in range(m)]
    for (i,j),a in weights.items():
        P[i][j]=a/m
    return P

H={(i,j):Q(1,4) for i in (0,1) for j in (0,1)}
H.update({(0,2):Q(1,2),(1,2):Q(1,2),(2,0):Q(1,2),(2,1):Q(1,2)})
assert core(from_entries(3,H))[0]=="K4"
H={(0,0):Q(1,4),(0,1):Q(1,4),(1,0):Q(1,2),(1,1):Q(1,2)}
for j in (2,3):
    H[0,j]=H[j,j-2]=Q(1,4)
    H[j,j]=Q(3,4)
assert core(from_entries(4,H))[0]=="two_double_one_single"
H={}
for j in (1,2,3,4):
    H[0,j]=H[j,0]=Q(1,4)
    H[j,j]=Q(3,4)
assert core(from_entries(5,H))[0]=="four_strand"

assert si((0,2,0),{(0,1):1,(1,2):2,(0,2):1})==(2,0,1)
assert si((0,0,0),{(0,1):1,(1,2):1})==(1,1,1)
assert si((2,2,2),{(0,1):-1,(1,2):-1,(0,2):-1})==(0,1,2)
assert si((0,0,0,0),{(0,1):1,(1,2):1,(2,3):1,(0,3):1})==(1,2,1)


def robin(alpha):
    lo,hi=0.,4*pi
    for _ in range(60):
        x=(lo+hi)/2
        if x*tan(x/8)/2>alpha:
            hi=x
        else:
            lo=x
    return ((lo+hi)/2)**2/4

F=[]
for m in (66,134):
    for alpha in (Q(1,4),Q(2),Q(10)):
        x,y=bracket(m,alpha/(2*m),bits=25)
        gid=float((x+y)/2)*m*m
        ref=robin(float(alpha))
        assert abs(gid/ref-1)<.14,(m,alpha,gid,ref)
        F.append(round(gid/ref,6))
X=[]
for m in (66,135,203):
    # epsilon near its useful vanishing-connector regime; not finite optima.
    eps=Q(1,2*(1+int(m**.25)))
    x,y=bracket(m,eps,bits=24)
    gid=float((x+y)/2)*m*m/(4*pi*pi)
    assert .65<gid<1.06,(m,gid)
    X.append(round(gid,6))

# Independent determinant identity in the cycle-plus-two-tails bound.
num=0
for _ in range(160):
    p,q,x,y=composition(60,4)
    if max(p,q,x,y)>=30:
        continue
    p,q,x,y=[z*pi/30 for z in (p,q,x,y)]
    u,v=sin(p)*sin(q),sin(x)*sin(y)
    c=cos(p+q)
    C=1/tan(x)+1/tan(y)
    S=1/sin(x)+1/sin(y)
    lhs=((1/tan(p)+C)*(1/tan(q)+C)-S*S)*u*v
    rhs=(c+u)*v-(1-c*c)-2*(1-c)*u
    assert abs(lhs-rhs)<1e-11 and rhs<0
    num+=1

print(f"PASS {cnt} exact dense-vs-sparse brackets and recognized cores, 3 other core controls, 4 inertia controls, "
      f"{len(F)} finite Robin controls, {len(X)} contracted-limit diagnostics, {num} Dirichlet determinant checks")
print("finite Robin ratios:", *F)
print("normalized shrinking connector diagnostics:", *X)
