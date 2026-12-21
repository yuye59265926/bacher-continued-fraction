"""Author replay A303, no prior tool dependency."""
from fractions import Fraction as F
from itertools import combinations, product
from math import cos, pi, sqrt
from pathlib import Path
import random
import runpy

if "hardcore_moments" not in globals():
    api=runpy.run_path(str(Path(__file__).with_name(
        "t-tool-2026-cyclic-ladder-winding-covariance.py")))
    for key in ("hardcore_moments","covariance","decomposition","ladder",
                "window","winding_vector","parameters"):
        globals()[key]=api[key]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def brute(L,top,bottom,rungs):
    E=ladder(L)
    adj=[[] for _ in range(2*L)]
    wt=tuple(map(F,tuple(top)+tuple(bottom)+tuple(rungs)))
    for i,(a,b) in enumerate(E):
        adj[a].append((b,i)); adj[b].append((a,i))
    P=F(0); M=[F(0)]*len(E); C=[[F(0)]*len(E) for _ in E]
    def rec(mask,chosen,mass):
        nonlocal P
        if not mask:
            P+=mass
            for i in chosen:
                M[i]+=mass
                for j in chosen:
                    C[i][j]+=mass
            return
        bit=mask&-mask
        v=bit.bit_length()-1
        for w,i in adj[v]:
            if mask>>w&1:
                rec(mask ^ bit ^ (1<<w),chosen+(i,),mass*wt[i])
    rec((1<<(2*L))-1,(),F(1))
    mu=tuple(x/P for x in M)
    return P,mu,tuple(tuple(a/P-mu[i]*mu[j] for j,a in enumerate(row))
                      for i,row in enumerate(C))


def rank(A):
    t=[list(a) for a in A];r=0
    for j in range(len(t[0])):
        u=next((u for u in range(r,len(t)) if t[u][j]),None)
        if u is None:
            continue
        t[r],t[u]=t[u],t[r]
        for v in range(r+1,len(t)):
            if t[v][j]:
                a=t[v][j]/t[r][j]
                for k in range(j,len(t[0])):
                    t[v][k]-=a*t[r][k]
        r+=1
        if r==len(t):
            break
    return r


def ring_brute(lam):
    n=len(lam)
    Z=F(0);m=[F(0)]*n;M=[[F(0)]*n for _ in lam]
    for x in product(range(2),repeat=n):
        if any(x[i]*x[(i+1)%n] for i in range(n)):
            continue
        w=F(1)
        for a,b in zip(lam,x):
            if b:
                w*=a
        Z+=w
        for i in range(n):
            m[i]+=w*x[i]
            for j in range(n):
                M[i][j]+=w*x[i]*x[j]
    return Z,tuple(a/Z for a in m),tuple(
        tuple(w/Z-m[i]*m[j]/Z**2 for j,w in enumerate(row))
        for i,row in enumerate(M))


def check_weights(v,h):
    L=len(v)
    P,mu,C=covariance(v,h)
    assert (P,mu,C)==brute(L,h,h,v)
    de=decomposition(v,h)
    w=winding_vector(L)
    assert tuple(dot(row,w) for row in C)==tuple(de["winding_eigenvalue"]*a for a in w)
    assert de["rank"]==rank(C)==L+1 and de["partition"]==P
    I=tuple(map(F,de["activity"]))
    assert hardcore_moments(I)==ring_brute(I)
    a,b=min(I),max(I)
    eta=a/(2*(1+b)**3)
    assert eta<=min(mu)<=max(mu)<=1-2*eta
    low,high=window(I)
    t=[tuple(int(i==j) for i in range(L)) for j in range(L)]
    for y in t+[tuple((-1)**j for j in range(L)),(1,)*L]:
        V=y+y+tuple(-y[i]-y[(i-1)%L] for i in range(L))
        r=sum(vv*dot(row,V) for vv,row in zip(V,C))/dot(V,V)
        assert low<=r<=high
    return P,mu,C


def main():
    rng=random.Random(780)
    den=[]
    for L in (4,6,8,10):
        Z,m,C=check_weights([1]*L,[1]*L); den.append(Z)
        assert min(m)>=F(1,4) and max(m)<F(1,2)
        phi=(1+sqrt(5))/2; q=-phi**-2; Q=q**L
        u=1/(phi**2+1); v=1-u
        rho=(u+v*Q)/(1+Q); r=2/float(Z)
        for k in range(L):
            c=cos(2*pi*k/L)
            H=u*v*(1-Q)/(1+Q)*(1-q*q)/(1-2*q*c+q*q)
            if not k:
                H+=L*(u-v)**2*Q/(1+Q)**2
            ep=(4+2*c)*((1-r)*H+(r*(1-r)*L*(.5-rho)**2 if not k else 0))
            y=tuple(cos(2*pi*k*i/L) for i in range(L))
            Y=y+y+tuple(-y[i]-y[(i-1)%L] for i in range(L))
            assert max(abs(dot(a,Y)-ep*b) for a,b in zip(C,Y))<1e-10
    assert den==[9,20,49,125]
    values=(F(1,2),F(2,3),F(1),F(5,4),F(2))
    for L in (4,6,8,10):
        for _ in range(5):
            v=[rng.choice(values) for i in range(L)]
            h=[rng.choice(values) for i in range(L)]
            check_weights(v,h)
    # Removing paired horizontal weights generally destroys exact decoupling.
    _,_,C=brute(4,[2,1,2,1],[1]*4,[1]*4)
    w=winding_vector(4)
    img=tuple(dot(row,w) for row in C)
    assert any(x!=0 for x in img[8:]) and all(w[i]==0 for i in range(8,12))
    # Large n, integer auxiliary transfer plus exponentially small true mode.
    for L in (16,32,64,128,256):
        q=decomposition([1]*L,[1]*L)
        a,b=0,1
        for _ in range(L):
            a,b=b,a+b
        assert q["partition"]==2*b-a+2 and q["winding_eigenvalue"]==L/q["partition"]
    print("PASS: 4 unweighted and 20 inhomogeneous ladders brute force, "
          "hard-core moments/rank, 28 uniform Fourier modes, exact weighted "
          "winding, asymmetric failure and n=256 partition tail.")

if __name__=="__main__":
    main()
