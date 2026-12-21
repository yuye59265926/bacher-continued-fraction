"""A339: split-column budgets for finite transportation tables.

All masses are exact, positive marginals normalized to one. Matrix P[i][j]
is joint mass, not a conditional probability. For most routines use int,
Fraction, or a rational string (not float). Standard library only.

canonicalize(P,r[,exceptional]) gives P', and a q-stationary row-stochastic
postprocessor K with P'=P*K, allowing splits only at r largest q columns.
If exceptional is supplied, it marks columns not subject to a common
(possibly nonconvex) restriction on the conditional column laws; the
routine cannot itself check an arbitrary law restriction.

binary_opt minimizes squared maximal correlation exactly for two rows.
threshold_witness is exact for any row count, but potentially exponential
or pseudo-polynomial in the scaled integer masses; it is not an SDP solver.
"""
from fractions import Fraction as Q
from math import lcm


def f(x):
    if not isinstance(x,(str,int,Q)):
        raise TypeError("input rational values exactly")
    return Q(x)


def marg(p):
    p=tuple(map(f,p))
    if not p or min(p)<=0 or sum(p)!=1:
        raise ValueError("positive probability marginal required")
    return p


def unpack(P):
    P=tuple(tuple(map(f,row)) for row in P)
    if not P or not P[0] or any(len(row)!=len(P[0]) or min(row)<0 for row in P):
        raise ValueError("invalid joint table")
    return P,marg(map(sum,P)),marg(map(sum,zip(*P)))


def top(q,r):
    if not isinstance(r,int) or not 0<=r<=len(q):
        raise ValueError("split budget must lie in 0..n")
    return tuple(sorted(range(len(q)),key=lambda j:(-q[j],j))[:r])


def splitcols(P):
    P,p,q=unpack(P)
    return tuple(j for j in range(len(q)) if sum(row[j]>0 for row in P)>1)


def product_matrix(A,B):
    return tuple(tuple(sum((x*y for x,y in zip(row,col)),Q(0))
                       for col in zip(*B)) for row in A)


def canonicalize(P,r,exceptional=None):
    P,p,q=unpack(P)
    T=top(q,r)
    Tset=set(T)
    if exceptional is None:
        E=set(splitcols(P))
    else:
        E=set(exceptional)
        if any(not isinstance(j,int) or not 0<=j<len(q) for j in E):
            raise ValueError("invalid exceptional column")
    if len(E)>r:
        raise ValueError("budget exceeded")
    n=len(q)
    K=[[Q(0) for j in q] for i in q]
    if not r:
        for j in range(n):
            K[j][j]=Q(1)
        return P,tuple(map(tuple,K)),T
    # Pad with top positions only, then pair the moved exceptional positions.
    for j in T:
        if len(E)==r:
            break
        E.add(j)
    old=sorted(E-Tset)
    new=sorted(Tset-E)
    assert len(old)==len(new)
    J=dict(zip(new,old))
    ST=sum(q[j] for j in T)
    for j in range(n):
        if j in E:
            pool=Q(1)
        elif j in J:
            i=J[j]
            K[j][i]=q[i]/q[j]
            pool=1-K[j][i]
        else:
            K[j][j]=Q(1)
            pool=Q(0)
        for k in T:
            K[j][k]+=pool*q[k]/ST
    K=tuple(map(tuple,K))
    return product_matrix(P,K),K,T


def joint_from_assignment(p,q,T,I,labels):
    """Labels align with list I of constrained columns, no implicit sorting."""
    m,n=len(p),len(q)
    a=[Q(0)]*m
    P=[[Q(0) for j in q] for i in p]
    for j,i in zip(I,labels,strict=True):
        if not 0<=i<m:
            raise ValueError("invalid row label")
        P[i][j]=q[j]
        a[i]+=q[j]
    b=tuple(x-y for x,y in zip(p,a))
    if min(b)<0:
        return None
    S=sum((q[j] for j in T),Q(0))
    if S:
        for i in range(m):
            for j in T:
                P[i][j]=q[j]*b[i]/S
    return tuple(map(tuple,P))


def binary_opt(p,q,r):
    """Returns (minimum rho^2, coupling) or None. Subset sum DP."""
    p,q=marg(p),marg(q)
    if len(p)!=2:
        raise ValueError("binary_opt requires two rows")
    T=top(q,r)
    I=tuple(j for j in range(len(q)) if j not in set(T))
    S=sum((q[j] for j in T),Q(0))
    states={Q(0):0}
    for z,j in enumerate(I):
        for a,mask in tuple(states.items()):
            a1=a+q[j]
            if a1<=p[0] and a1 not in states:
                states[a1]=mask | (1<<z)
    cand=(a for a in states if p[0]-S<=a<=p[0])
    a=min(cand,default=None,key=lambda a:(abs(a-(p[0]-S/2)),a))
    if a is None:
        return None
    labels=tuple(0 if states[a]>>z & 1 else 1 for z in range(len(I)))
    value=1-(p[0]-a)*(S-p[0]+a)/(S*p[0]*p[1]) if S else Q(1)
    return value,joint_from_assignment(p,q,T,I,labels)


def gram(P):
    P,p,q=unpack(P)
    return tuple(tuple(sum((x*y/z for x,y,z in zip(row,col,q)),Q(0))
                       for col in P) for row in P)


def psd(A):
    """Exact rational Schur elimination, including zero pivots."""
    A=[list(map(f,row)) for row in A]
    n=len(A)
    for i in range(n):
        d=A[i][i]
        if d<0:
            return False
        if not d:
            if any(A[i][j] for j in range(i+1,n)):
                return False
        else:
            for j in range(i+1,n):
                for k in range(j,n):
                    A[j][k]-=A[i][j]*A[i][k]/d
                    A[k][j]=A[j][k]
    return True


def passes_rho_squared(P,theta):
    P,p,q=unpack(P)
    theta=f(theta)
    if not 0<=theta<=1:
        raise ValueError("rho squared threshold must lie in [0,1]")
    G=gram(P)
    return psd(tuple(tuple((theta*p[i] if i==j else 0)
                           +(1-theta)*p[i]*p[j]-G[i][j]
                           for j in range(len(p))) for i in range(len(p))))


def threshold_witness(p,q,r,theta):
    """Find an exact witness for rho^2 <= theta or return None.
    DP stores an assignment per distinct partial vector of pure row loads.
    """
    p,q=marg(p),marg(q)
    theta=f(theta)
    if not 0<=theta<=1:
        raise ValueError("rho squared threshold must lie in [0,1]")
    T=top(q,r)
    I=tuple(j for j in range(len(q)) if j not in set(T))
    m=len(p)
    D=lcm(*(v.denominator for v in (*p,*q)))
    cap=tuple(int(D*x) for x in p)
    mass=tuple(int(D*x) for x in q)
    states={(0,)*(m-1):()}
    total=0
    for j in I:
        w=mass[j]
        new={}
        for v,path in states.items():
            if total-sum(v)+w<=cap[-1]:
                new.setdefault(v,path+(m-1,))
            for i in range(m-1):
                if v[i]+w<=cap[i]:
                    nxt=v[:i]+(v[i]+w,)+v[i+1:]
                    new.setdefault(nxt,path+(i,))
        states=new
        total+=w
    for v,lab in states.items():
        P=joint_from_assignment(p,q,T,I,lab)
        if passes_rho_squared(P,theta):
            return P
    return None


def three_partition_instance(sizes,B):
    """Reduction at r=1; returns row marginal, column marginal, rho^2 target."""
    sizes=tuple(sizes)
    m,rem=divmod(len(sizes),3)
    if not (not rem and m>=2 and B>0 and sum(sizes)==m*B
            and all(B<4*a<2*B for a in sizes)):
        raise ValueError("not a canonical 3-partition instance")
    D=2*m*m*B
    A=Q(1,2*m)
    return (Q(1,m),)*m,(1-A,)+tuple(Q(a,D) for a in sizes),A
