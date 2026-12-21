"""Cold replay of #837; same-dir A360, A359, with A358 optional for limit control."""
from pathlib import Path
from runpy import run_path
from fractions import Fraction as F
from random import Random
M=run_path(str(Path(__file__).with_name("t-tool-2026-port-stress-flag.py")))
flag,trial,ev,square,data=(M[k] for k in ("stress_flag","dyadic_trial","evaluate","square_example","data"))

def direct(n,p,edges,w):
    # Full Laplacian harmonic extension, no weak-design force formula.
    N=len(p);d=len(p[0]);L=[[F(0)]*N for _ in p]
    for t,(a,b,l) in zip(w,edges):
        L[a][a]+=t;L[b][b]+=t;L[a][b]-=t;L[b][a]-=t
    M=[L[i][:n]+[-sum(L[i][j]*p[j][v] for j in range(n,N))
                 for v in range(d)] for i in range(n)]
    det=F(1)
    for j in range(n):
        a=M[j][j]
        assert a>0
        det*=a
        M[j]=[x/a for x in M[j]]
        for i in range(n):
            if i!=j:
                a=M[i][j]
                M[i]=[x-a*y for x,y in zip(M[i],M[j])]
    q=[row[n:] for row in M]+list(p[n:])
    E=sum(t*sum((x-y)**2 for x,y in zip(q[a],q[b])) for t,(a,b,_) in zip(w,edges))
    return det,sum(t*l for t,(_,_,l) in zip(w,edges))-E

def chain(h):
    n=h+1
    Q=[[0]*n for _ in range(n)]
    for i in range(1,n):
        Q[i]=Q[i-1][:]
        Q[i][i]+=1
    P=Q+[[-1]+[0]*h,[1]+[0]*h]
    E=[(0,n,1),(0,n+1,1)]
    for i in range(1,n):
        z=Q[i][:]
        z[i]+=1
        P.append(z)
        E.extend(((i-1,i,1),(i,n+i+1,1)))
    return n,tuple(map(tuple,P)),tuple(E)

rng=Random(837360)
counts=0
for n,P,E in (chain(0),chain(1),chain(2),chain(3),square(),square(True)):
    f=flag(n,P,E)
    if n==4 and len(E)==9:
        assert tuple(x["rank"] for x in f["levels"])==(1,3,4)
        assert f["eigen"]==(F(1),F(1,2),F(1,2),F(1,4)) and f["slope"]==F(9,4)
    elif n==5:
        assert f["edge"][9]==0 and f["tight_stall"][0]==(9,)
        P1=list(P);P1[4]=(0,0,0,0,F(1,2))
        f1=flag(n,P1,E)
        assert f1["tight_stall"] is None and f1["eigen"]==f["eigen"]
        assert tuple(x["span_basis"] for x in f["levels"])==tuple(x["span_basis"] for x in f1["levels"])
    else:
        assert f["eigen"]==tuple(F(1,1<<j) for j in range(n))
    Y=[tuple(F(x,3) for x in v) for v in P]
    Y[n]=tuple(a+(F(1,20) if j==len(Y[n])-1 else 0) for j,a in enumerate(Y[n]))
    for rep in range(6):
        w=tuple(F(rng.randrange(1,20),rng.randrange(1,11)) for _ in E)
        delta=F(rng.randrange(1,10),11)
        d0,c0=direct(n,P,E,w);d1,c1=direct(n,Y,E,w)
        assert d0==d1 and ev(n,P,E,w,Y,delta)==(d0,(1-delta)*c0+delta*c1)
        counts+=1
    for bits in (4,10,18):
        d,w=trial(f,bits)
        det,c=ev(n,P,E,w,Y,d)
        B=d.denominator.bit_length()-1
        power=B*f["slope"]
        assert power.denominator==1 and 0<det/F(2**int(power))<1000
        assert det/F(2**int(power))>F(1,100000) and c<150
# A true caveat: the spectral/edge upper exponents do not force edge positivity.
# The two roots have stage-0 certificates when four child vectors cancel.
S=((0,1,0),(0,-1,0),(0,0,1),(0,0,-1))
P=((0,0,0),)+S+((-1,0,0),(1,0,0))+tuple(tuple(2*a for a in x) for x in S)
E=((0,5,1),(0,6,1))+tuple(e for j in range(4) for e in ((0,1+j,1),(1+j,7+j,1)))
f=flag(5,P,E)
assert f["edge"]==(F(1),)*10
# For the radial window, the exact fully symmetric solution from (2) opens roots.
delta=F(1,53);w=(F(0),F(0))+(F(5,8)/delta,)*8
d,c=ev(5,P,E,w,delta=delta)
assert c==5 and d>0
# Growing a root edge is strictly adverse: first derivative at the symmetric optimum.
assert 1/(F(5,4)/delta)-delta == -delta/5
print("PASS:",counts,"exact nonradial Dirichlet checks; 18 scaled witnesses;",
      "cycle ranks (1,3,4); tight stall / alternate extension / edge-open controls")
