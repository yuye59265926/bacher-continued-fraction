"""A418: rational port equalization and arbitrary-arm double-hub sharp cap.
Positive source lengths and weighted edge conductances. All q are squared.
The algebraic feasibility/bracket routines use Fraction; profile() is display only.
"""
from fractions import Fraction as F
from math import sqrt
from itertools import combinations

def _roots2(X,Y,R):
    """sqrt(X)+sqrt(Y)>=R, all data rational, roots nonnegative."""
    if X<0 or Y<0:raise ValueError("negative radicand")
    if R<=0:return True
    y=R*R-X-Y
    return y<=0 or 4*X*Y>=y*y

def fork_square_feasible(m,a,n,b,L,q):
    """Exact fixed internally uniform two-center tree threshold."""
    a,b,L,q=map(F,(a,b,L,q))
    if min(m,n,a,b,L)<=0:raise ValueError("positive counts and lengths")
    U,V=2*(1-F(1,m)),2*(1-F(1,n))
    D=(a+b+L)**2;A=U*a*a;B=V*b*b
    if D<A+B:return q>=max(min(U,D/(a*a)),min(V,D/(b*b)))
    if q<max(U,V):return False
    X,Y,Z,S=(q-U)*a*a,(q-V)*b*b,q*L*L,D-A-B
    return S<=Z or _roots2(X*Y,S*Z,(S+Z-X-Y)/2)

def fork_square_bracket(m,a,n,b,L,steps=48):
    a,b,L=map(F,(a,b,L))
    U,V=2*(1-F(1,m)),2*(1-F(1,n))
    if (a+b+L)**2<U*a*a+V*b*b:
        D=(a+b+L)**2
        q=max(min(U,D/(a*a)),min(V,D/(b*b)))
        return q,q
    lo,hi=max(U,V),F(3)
    if fork_square_feasible(m,a,n,b,L,lo):return lo,lo
    for _ in range(steps):
        z=(lo+hi)/2
        if fork_square_feasible(m,a,n,b,L,z):hi=z
        else:lo=z
    return lo,hi

def topology_feasible(m,n,q):
    """Exact entire arbitrary-arm m,n two-hub topology threshold, m,n>=2."""
    if min(m,n)<2:raise ValueError("two real bouquets required")
    U,V=2*(1-F(1,m)),2*(1-F(1,n));q=F(q)
    if q<max(U,V):return False
    return _roots2(4*q*(q-U)/(U*U),4*q*(q-V)/(V*V),2*q*(1/U+1/V)-q-1)

def topology_bracket(m,n,steps=52):
    lo=max(2*(1-F(1,m)),2*(1-F(1,n)));hi=F(3)
    for _ in range(steps):
        z=(lo+hi)/2
        if topology_feasible(m,n,z):hi=z
        else:lo=z
    return lo,hi

def profile(m,n):
    """Float display (q, a, b, L), normalized by a+b+L=1."""
    lo,hi=topology_bracket(m,n,54);q=float((lo+hi)/2)
    r=sqrt(q);u=sqrt(q-2*(1-1/m));v=sqrt(q-2*(1-1/n))
    return q,1/(r*(r+u)),1/(r*(r+v)),(q-1)/(2*q)

def port_equalize(arms,spokes,ports,core_budget,q):
    """Exact algebra certificate for a fixed stress and trial q>=1.
    arms[i] and spokes[i] are equal-size arrays for one hub.
    ports is a list of (i,j,k_ij,d_ij), where k is reduced ghost conductance
    and d is the distance between hubs in the ORIGINAL metric core.
    core_budget=sum s_e*ell_e**2 on core edges. Returns exact trace and
    budget before/after, the new group means, and exact slack improvement.
    Use the same ghost and core conductances when replacing arms.
    """
    a=tuple(tuple(map(F,r)) for r in arms)
    c=tuple(tuple(map(F,r)) for r in spokes)
    q=F(q);core_budget=F(core_budget)
    if not a or len(c)!=len(a) or q<1 or core_budget<0:
        raise ValueError("invalid data")
    T=[];M=[];V=[];J=[];degree=[F(0)]*len(a)
    for p,r in zip(a,c):
        if not p or len(p)!=len(r) or min(p)<=0 or min(r)<0:
            raise ValueError("positive arms and nonnegative spoke weights required")
        z=sum(r);T.append(z)
        if not z:
            M.append(sum(p)/len(p));V.append(F(0));J.append(F(0));continue
        u=[x*y/z for x,y in zip(p,r)]
        mean=sum(u);M.append(mean)
        V.append(sum(y*x*x/z for x,y in zip(p,r)))
        J.append(sum(x*x for x in u))
    cross=F(0)
    for i,j,k,d in ports:
        k,d=F(k),F(d)
        if not 0<=i<j<len(a) or min(k,d)<0:raise ValueError("invalid ghost edges")
        degree[i]+=k;degree[j]+=k
        cross+=k*(2*M[i]*M[j]+2*d*(M[i]+M[j])+d*d)
    if any(s>t for s,t in zip(degree,T)):raise ValueError("ghost degree exceeds spoke total")
    left=sum(t*v for t,v in zip(T,V));equal=sum(t*m*m for t,m in zip(T,M))
    raw=left+sum((t-s)*(m*m-2*x) for t,s,m,x in zip(T,degree,M,J))+cross
    sym=equal+sum((t-s)*m*m*(1-F(2,len(p))) for t,s,m,p in zip(T,degree,M,a))+cross
    B=left+core_budget;C=equal+core_budget
    gap=(sym-q*C)-(raw-q*B)
    assert gap>=0
    return raw,B,sym,C,tuple(M),gap

def two_hub_ports(A,B,g,L):
    """Series reduction between the two ghost terminals."""
    A,B,g,L=map(F,(A,B,g,L))
    if min(A,B,g)<0 or L<=0:raise ValueError("invalid data")
    k=(1/A+1/B+1/g)**-1 if min(A,B,g)>0 else F(0)
    return ((0,1,k,L),)
