"""A303: exact covariance on a circular ladder with row-symmetric weights.
Also exports exact ring hard-core moments for arbitrary positive activities.
Prism edge order: top L, bottom L, rungs L. Standard library, O(L^2) arithmetic.
"""
from fractions import Fraction as F
from math import prod


def ladder(L):
    if L<4 or L%2:
        raise ValueError("even circumference L >= 4 required")
    top=tuple((i,(i+1)%L) for i in range(L))
    bottom=tuple((L+i,L+(i+1)%L) for i in range(L))
    return top+bottom+tuple((i,L+i) for i in range(L))


def mul(A,B):
    a,b,c,d=A
    e,f,g,h=B
    return a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h


def trace(A):
    return A[0]+A[3]


def hardcore_moments(activity, moments=True):
    """Partition, marginal means, covariance; positive rational activities."""
    k=tuple(map(F,activity))
    L=len(k)
    if L<3 or min(k)<=0:
        raise ValueError("positive activities on a ring of length >= 3 required")
    T=[(1,a,1,0) for a in k]
    I=(1,0,0,1)
    prod0=I
    for t in T:
        prod0=mul(prod0,t)
    Z=trace(prod0)
    if not moments:
        return Z
    arc=[]
    for i in range(L):
        row=[I]
        for j in range(L-1):
            row.append(mul(row[-1],T[(i+j)%L]))
        arc.append(row)
    A=[(0,k[i],0,0) for i in range(L)]
    mean=tuple(trace(mul(A[i],arc[(i+1)%L][L-1]))/Z for i in range(L))
    cov=[[F(0)]*L for _ in range(L)]
    for i in range(L):
        cov[i][i]=mean[i]*(1-mean[i])
        for j in range(i+1,L):
            left=mul(A[i],arc[(i+1)%L][j-i-1])
            right=mul(A[j],arc[(j+1)%L][L-j+i-1])
            cov[i][j]=cov[j][i]=trace(mul(left,right))/Z-mean[i]*mean[j]
    return Z,mean,tuple(tuple(row) for row in cov)


def parameters(rungs,horizontal):
    v=tuple(map(F,rungs)); h=tuple(map(F,horizontal));L=len(v)
    if L<4 or L%2 or len(h)!=L or min(v+h)<=0:
        raise ValueError("even L >= 4 and two positive weight arrays of length L")
    act=tuple(h[i]**2/(v[i]*v[(i+1)%L]) for i in range(L))
    rare=prod(h)/prod(v)
    return act,rare,prod(v)


def winding_vector(L):
    ladder(L)
    a=tuple((-1)**i for i in range(L))
    return a+tuple(-i for i in a)+(0,)*L


def ladder_partition(rungs,horizontal):
    act,rare,base=parameters(rungs,horizontal)
    return base*(hardcore_moments(act,False)+2*rare)


def decomposition(rungs,horizontal):
    """Physical partition, rare mass, exact winding eigenvalue, true rank."""
    act,rare,base=parameters(rungs,horizontal)
    total=hardcore_moments(act,False)+2*rare
    L=len(act)
    return {"partition":base*total, "rare_probability":2*rare/total,
            "winding_eigenvalue":L*rare/total, "rank":L+1, "activity":act}


def covariance(rungs,horizontal):
    """Return physical partition, mean, exact covariance."""
    act,a,base=parameters(rungs,horizontal)
    z,m,C=hardcore_moments(act)
    total=z+2*a
    L=len(act)
    r=2*a/total
    b=tuple(F(1,2)-v for v in m)
    C0=tuple(tuple((1-r)*(C[i][j]+r*b[i]*b[j])
                   for j in range(L)) for i in range(L))
    mat=[((i,1),) for i in range(L)]*2 + [
        ((i,-1),((i-1)%L,-1)) for i in range(L)]
    shift=(0,)*(2*L)+(1,)*L
    y=tuple((1-r)*v+r/2 for v in m)
    mean=tuple(shift[i]+sum(c*y[j] for j,c in row)
               for i,row in enumerate(mat))
    w=winding_vector(L)
    cov=tuple(tuple(sum(u*v*C0[a][b] for a,u in p for b,v in q)+
                    r*w[i]*w[j]/4 for j,q in enumerate(mat))
              for i,p in enumerate(mat))
    return base*total,mean,cov


def window(activity):
    """Proved uniform-in-L bound on the L ordinary positive eigenvalues."""
    activity=tuple(map(F,activity))
    a=min(activity)
    b=max(activity)
    if a<=0:
        raise ValueError("activities must be positive")
    rho=b/(1+b)
    # Lower: color-class conditioning + projection norm.
    # Upper: path coupling, plus uniform bound L*s^(L/2).
    s=b/(1+b)
    low=a/((1+b)**4)/2
    high=6*((1+rho)/(4*(1-rho))+s/(1-s)**2)
    return low,high
