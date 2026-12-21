"""Dyadic binary-tree sharp Helly lower bounds; exact three-dimensional replay.
Neighboring A395 is the only dependency. Points live in a simplex affine chart
with metric dot/2. A retained symbol (a,b,m) means a+b/sqrt(m); all a,b lie
in the same affine/transverse charts. No auxiliary separation dimension.
"""
from fractions import Fraction as Q
from pathlib import Path
import runpy
A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-property-a-terminal-certificate.py")))
dot,plus,minus,scale=(A[j] for j in ("dot","plus","minus","scale"))


def sign(a):return (a>0)-(a<0)


def linear_radical_sign(a,b,m):
    """Exact sign of a+b/sqrt(m), m a positive rational."""
    a,b,m=Q(a),Q(b),Q(m)
    if m<=0:raise ValueError("positive radicand required")
    s,t=sign(a),sign(b)
    if not s:return t
    if not t or s==t:return s
    return s*sign(m*a*a-b*b)


def two_radicals_zero(a,b,m,c,n):
    """Exact zero test a+b/sqrt(m)+c/sqrt(n)=0; no root factorization."""
    a,b,m,c,n=map(Q,(a,b,m,c,n))
    if m<=0 or n<=0:raise ValueError("positive radicands required")
    if not b:return linear_radical_sign(a,c,n)==0
    if not c:return linear_radical_sign(a,b,m)==0
    r,s=b*b/m,c*c/n
    p=(a*a-r-s)/2
    if p*p!=r*s or sign(p)!=sign(b*c):return False
    st=sign(b) if sign(b)==sign(c) else sign(b)*sign(r-s)
    return st==-sign(a)


def same_point(P,Q0):
    a,b,m=P;c,d,n=Q0
    return all(two_radicals_zero(x-y,u,m,-v,n) for x,u,y,v in zip(a,b,c,d,strict=True))


def binary(M):
    if type(M) is not int or M<1:raise ValueError("positive integer coverage")
    h=(2*M-1).bit_length()
    l=(M-1).bit_length()+2
    V=list(range((1<<(h+1))-1));E=[((u-1)//2,u) for u in V[1:]]
    mass={u:Q(1,1<<((u+1).bit_length()-1)) for u in V}
    C={0:0}
    for u in V:
        a=2*u+1;b=a+1
        if b in mass:
            banned={C[u]} if u==0 else {C[u],C[(u-1)//2]}
            p,q,*_= [j for j in range(4) if j not in banned]
            C[a]=p;C[b]=q
    return V,E,mass,C,l,h


def build(M):
    V,E,mu,C,l,h=binary(M)
    d=A["build"](V,E,mu,M,Q(1,6*l),color=C)
    old=d["targets"];new={}
    delta=d["t"]/100
    q=len(next(iter(d["X"].values())))
    e=(Q(1),Q(-1))+(Q(0),)*(q-2)
    for i,v in enumerate(V,1):
        a,b,m,_=old[v]
        for j in list(range(i,len(V)+1))+list(range(1,i)):
            x=(plus(a,scale(delta*Q(j,len(V)+1),e)),b,m)
            if not any(same_point(x,y) for y in new.values()):
                new[v]=x;break
        else:
            raise ArithmeticError("each old point forbids at most one scalar shift")
    return d|dict(tree_height=h,log_bound=l,true_targets=new)


def place(d,selected):
    S=set(selected)
    Y,_,bounds,_=A["place"](d,S)
    Y={u:p[:-1] for u,p in Y.items()}  # the extra coordinate was zero at every hub
    T=d["true_targets"];leaves={}
    for u,q in T.items():
        if u not in S:
            leaves[u]=Y[u];continue
        a,b,m=T[u]
        p=minus(Y[u],a)
        h=dot(p,p)+dot(b,b)/m-1
        g=-2*dot(p,b)
        assert linear_radical_sign(h,g,m)<0
        leaves[u]=T[u]
    assert all(q<1 for q in bounds.values())
    return Y,leaves,bounds
