"""A359: exact minimal cancellation-face certificate and symmetric port-star solve.
Face enumeration is exponential; nonsymmetric finite stars get a scorer only.
Same-directory A358 t-tool-2026-angle-port-crossover.py supplies exact radicals.
"""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def lin(rows,b):
    """Solve a possibly overdetermined rational system with independent columns."""
    z=[list(map(F,r))+[F(v)] for r,v in zip(rows,b)]
    m,n=len(z),len(z[0])-1
    if m<n:
        return None
    for j in range(n):
        pivot=next((i for i in range(j,m) if z[i][j]),None)
        if pivot is None:
            return None
        z[j],z[pivot]=z[pivot],z[j]
        a=z[j][j];z[j]=[v/a for v in z[j]]
        for i in range(m):
            if i!=j and z[i][j]:
                a=z[i][j];z[i]=[v-a*w for v,w in zip(z[i],z[j])]
    if any(z[i][-1] for i in range(n,m)):
        return None
    return tuple(z[i][-1] for i in range(n))

def blend(weights,vecs,d):
    return tuple(sum((w*v[i] for w,v in zip(weights,vecs)),F(0)) for i in range(d))

def face(vectors):
    """Return I,J, strictly positive relation on I, projections, separator.
    Vector arithmetic is exact Fraction. Unit vectors are needed for the port
    theorem, not by this geometric helper. Works without 0 in the convex hull.
    """
    V=tuple(tuple(map(F,v)) for v in vectors)
    if not V or not V[0] or any(len(v)!=len(V[0]) for v in V):
        raise ValueError("nonempty equal-dimensional coordinates required")
    d,m=len(V[0]),len(V)
    alpha=[F(0)]*m
    count=0
    for s in range(1,min(m,d+1)+1):
        for ii in combinations(range(m),s):
            c=lin([[V[i][j] for i in ii] for j in range(d)]+[[1]*s],[0]*d+[1])
            if c is not None and min(c)>=0:
                count+=1
                for i,v in zip(ii,c):
                    alpha[i]+=v
    if count:
        alpha=[x/count for x in alpha]
    I=tuple(i for i,v in enumerate(alpha) if v>0)
    J=tuple(i for i,v in enumerate(alpha) if not v)
    B=[]
    for i in I:
        T=B+[V[i]]
        if lin([[dot(x,y) for x in T] for y in T],[0]*len(T)) is not None:
            B=T
    E=[]
    for v in V:
        z=lin([[dot(x,y) for x in B] for y in B],[dot(x,v) for x in B]) if B else ()
        E.append(tuple(a-b for a,b in zip(v,blend(z,B,d))))
    sep=tuple(F(0) for _ in range(d))
    if J:
        sep=None
        for s in range(1,min(len(J),d+1)+1):
            for ii in combinations(J,s):
                W=[E[i] for i in ii]
                K=[[dot(x,y) for x in W]+[F(1)] for y in W]+[[F(1)]*s+[F(0)]]
                c=lin(K,[0]*s+[1])
                if c is None or min(c[:-1])<0:
                    continue
                z=blend(c[:-1],W,d)
                if dot(z,z)>0 and all(dot(z,E[i])>=dot(z,z) for i in J):
                    sep=z; break
            if sep is not None:
                break
        if sep is None:
            raise AssertionError("minimal face separation not recovered")
    return I,J,tuple(alpha),tuple(E),sep

def gram(vectors,lift=0):
    """Lift denotes epsilon squared, not epsilon. Child directions only."""
    V=tuple(tuple(map(F,v)) for v in vectors)
    e=F(lift)
    if not V or not 0<=e<=1 or any(dot(x,x)!=1 for x in V):
        raise ValueError("expected unit children and squared lift in [0,1]")
    return tuple(tuple((1-e)*dot(x,y)+e*int(i==j) for j,y in enumerate(V))
                 for i,x in enumerate(V))

def eq_gram(m,lift):
    s=F(lift)
    if m<2 or not 0<=s<=1:
        raise ValueError("m>=2, lift in [0,1]")
    return tuple(tuple(F(1) if i==j else -(1-s)/(m-1)
                 for j in range(m)) for i in range(m))

def score(G,delta,w):
    """(det D, penalty), actual unbalanced weights allowed, algebraic compatible."""
    m=len(G)
    if all(isinstance(v,(int,F)) for v in w):
        w=tuple(map(F,w))
    a,b=w[:2]; A=a+b; xi=a-b
    H=[w[2*j+2]+w[2*j+3] for j in range(m)]
    k=[w[2*j+2]*w[2*j+3]/H[j] for j in range(m)]
    R=A+sum(k);det=R
    for h in H:
        det*=h
    Q=sum(k[i]*G[i][j]*k[j] for i in range(m) for j in range(m))
    loss=sum(h-4*t for h,t in zip(H,k))+(xi*xi+4*Q)/R
    return det,delta*sum(w)+(1-delta)*loss

def simplex_fit(m,delta,lift):
    """Exact regular-simplex lift. Returns (weights, root_open, t, detD)."""
    d,s=F(delta),F(lift)
    if m<2 or not 0<d<1 or not 0<=s<=1:
        raise ValueError("expected m>=2, delta in (0,1), squared lift in [0,1]")
    C=4*(m+2)*(1-d)*s/m
    opened=m*d>=3*d+C
    if opened:
        t=F(1)
    else:
        qs=run_path(str(Path(__file__).with_name("t-tool-2026-angle-port-crossover.py")))["qs"]
        t=2*m*d/(3*d+qs(9*d*d+4*C*m*d))
    R=(m+1)/(d*(1+3*t)+4*(1-d)*s*t*t/m)
    root=(1-t)*R/2
    branch=2*t*R/m
    return (root,root)+(branch,)*(2*m),opened,t,_pow(2*branch,m)*R

def _pow(x,n):
    y=1
    for _ in range(n):
        y=y*x
    return y

def negligible_limit_counts(i,j):
    """Closed limits for epsilon^2=o(delta). Returns q,s,root branch scale, P."""
    if min(i,j)<0 or i+j<1:
        raise ValueError("invalid I,J sizes")
    u=1+F(j,2)
    q,s=u,F(i,3)
    if s>q:
        q=s=(u+i)/4
    return q,s,(q-s)/2,u+i

if __name__=="__main__":
    v=((1,0),(-1,0),(0,1))
    print("I,J,relation:",face(v)[:3])
    w,opened,t,det=simplex_fit(4,F(1,11),F(1,100))
    print("positive-definite Gram, roots opened:",opened,"weights:",w)
