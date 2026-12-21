"""A317: exact fixed-frame real spectral tomography.

The normalized update is A+vv^T/||v||^2; frame representatives are rational.
Projector recovery takes exact rational directional weights; irrational
projector recovery follows the paper, not this Fractions-only routine.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt, prod


def primes(k):
    p=[]
    x=2
    while len(p)<k:
        if all(x%a for a in p if a*a<=x):
            p.append(x)
        x+=1
    return tuple(p)


def spectral_frame(n):
    if type(n) is not int or n<2:
        raise ValueError("dimension must be >=2")
    k=n//2
    p=primes(k)
    eps=F(p[-1]+1) if n%2 else F(0)  # singleton root, gamma>all p_i^2
    if n%2 and k>1:
        t=F(1,k)
        S=(k-1)*t*t
        alpha=(2*t/(1+S),)*(k-1)+((1-S)/(1+S),)
    else:
        alpha=(F(1),)*k
    u=tuple(x for a,g in zip(alpha,p) for x in (a,a*g))
    if n%2:
        u+=(eps,)
    if n==2:
        patterns=((),(0,))
    elif n==4:
        slots=(1,2,3)
        patterns=tuple(x for q in range(3) for x in combinations(slots,q))
    else:
        patterns=((),)+tuple(combinations(range(n),2))
    sign=tuple(tuple(-v if i in I else v for i,v in enumerate(u))
               for I in patterns)
    roots=[]
    for j in range(k):
        v=[F(0)]*n
        v[2*j]=F(1);v[2*j+1]=F(p[j])
        if n%2:
            v[-1]=eps
        roots.append(tuple(v))
    roots=tuple(roots)
    vs=sign+roots[:-1]
    assert len(vs)==n*n//2
    return {"n":n,"k":k,"primes":p,"singleton_weight":eps*eps,
            "alpha":alpha,"u":u,"sign_patterns":patterns,"frame":vs,
            "block_roots":roots,"norms_sq":tuple(sum(x*x for x in v) for v in vs)}


def solve(A,b,n=None):
    if n is None:
        n=len(A[0])
    M=[[F(v) for v in row]+[F(y)] for row,y in zip(A,b)]
    piv=[]
    for j in range(n):
        i=len(piv)
        k=next((k for k in range(i,len(M)) if M[k][j]),None)
        if k is None:
            continue
        M[i],M[k]=M[k],M[i]
        a=M[i][j]
        M[i]=[v/a for v in M[i]]
        for k,row in enumerate(M):
            if k!=i and row[j]:
                M[k]=[t-row[j]*w for t,w in zip(row,M[i])]
        piv.append(j)
    if any(not any(row[:-1]) and row[-1] for row in M):
        return None
    out=[F(0)]*n
    for i,j in enumerate(piv):
        out[j]=M[i][-1]
    return tuple(out)


def _cross(v,X):
    return 2*sum(v[i]*v[j]*X[i][j] for i,j in combinations(range(len(v)),2))


def projected_weights(FR,Y,normalized=True):
    """Known offdiag matrix and k block-weighted diagonal constraints."""
    n,k=FR["n"],FR["k"]
    if len(Y)!=len(FR["frame"]):
        raise ValueError("wrong count of directional weights")
    b=[F(y)*w if normalized else F(y) for y,w in zip(Y,FR["norms_sq"])]
    X=[[F(0)]*n for _ in range(n)]
    edges=tuple(combinations(range(n),2))
    s=FR["sign_patterns"]
    u=FR["u"]
    if n in (2,4):
        enc=[[F(1)]+[2*(-1)**((i in P)+(j in P)) for i,j in edges] for P in s]
        sol=solve(enc,b[:len(s)])
        C,w=sol[0],sol[1:]
    else:
        cut={e:(b[0]-y)/4 for e,y in zip(edges,b[1:len(s)])}
        q=[sum(v for e,v in cut.items() if i in e) for i in range(n)]
        S=sum(q)/(2*n-4)
        deg=[(y-S)/(n-4) for y in q]
        w=tuple((deg[i]+deg[j]-cut[i,j])/2 for i,j in edges)
        C=b[0]-2*sum(w)
    for (i,j),a in zip(edges,w):
        X[i][j]=X[j][i]=a/(u[i]*u[j])
    ds=[y-_cross(v,X) for y,v in zip(b[len(s):],FR["block_roots"][:-1])]
    A=FR["alpha"]
    ds.append((C-sum(z*a*a for z,a in zip(ds,A)))/A[-1]**2)
    return tuple(map(tuple,X)),tuple(ds)


def _sqrt_q(x):
    if x<0:
        raise ValueError("not a true exact projector edge row")
    a,b=isqrt(x.numerator),isqrt(x.denominator)
    if a*a!=x.numerator or b*b!=x.denominator:
        raise ValueError("irrational diagonal; this exact rational tool stops")
    return F(a,b)


def mul(A,B):
    return tuple(tuple(sum(a*b for a,b in zip(row,col)) for col in zip(*B)) for row in A)


def projector_from_weights(FR,Y,rank=None,*,normalized=True):
    """Exact rational reconstruction, diagonal branching not polynomial time."""
    X,d=projected_weights(FR,Y,normalized)
    opts=[]
    for row in X:
        s=_sqrt_q(1-4*sum(v*v for v in row))
        a,b=(1+s)/2,(1-s)/2
        opts.append((a,) if a==b else (a,b))
    for diag in product(*opts):
        if rank is not None and sum(diag)!=rank:
            continue
        if any(sum(x*v*v for x,v in zip(diag,u))!=b
               for b,u in zip(d,FR["block_roots"])):
            continue
        P=tuple(tuple(diag[i] if i==j else v for j,v in enumerate(row))
                for i,row in enumerate(X))
        if mul(P,P)==P:
            return P
    raise ValueError("no exact rational projector matches the inputs")


def characteristic(A):
    """Monic characteristic polynomial, coefficients in ascending order."""
    n=len(A)
    A=tuple(tuple(map(F,row)) for row in A)
    Z=A; traces=[]
    for j in range(n):
        traces.append(sum(Z[i][i] for i in range(n)))
        if j+1<n:
            Z=mul(Z,A)
    C=[F(1)]
    for j in range(1,n+1):
        C.append(-sum(C[j-k]*traces[k-1] for k in range(1,j+1))/j)
    return tuple(reversed(C))


def spectral_weights(p,updated,multiplicities):
    """p, updated: ascending monic polynomial coefficients; known distinct eigenvalues."""
    q=tuple(F(a)-F(b) for a,b in zip(p,updated))
    roots=tuple((F(l),m) for l,m in multiplicities)
    return tuple(sum(q[k]*comb(k,m-1)*l**(k-m+1) for k in range(m-1,len(q)))/
                 prod(((l-x)**r for x,r in roots if x!=l),start=F(1))
                 for l,m in roots)


def unit_update(A,v):
    s=sum(x*x for x in v)
    return tuple(tuple(F(a)+v[i]*v[j]/s for j,a in enumerate(row))
                 for i,row in enumerate(A))


def paired_diagonal_matrix(FR,pairs):
    """k by k rational matrix of block tests on one paired-diagonal subspace."""
    return tuple(tuple(v[i]**2-v[j]**2 for i,j in pairs) for v in FR["block_roots"])


def sector_inverse_bound(FR):
    """Universal explicit bound for inverse infinity norm of paired k-by-k tests.

    This uses the integer numerator determinant bound, not numerical condition
    estimation. It is intentionally conservative.
    """
    n,k=FR["n"],FR["k"]
    s=FR["singleton_weight"]
    H=s.denominator
    B=max(F(1),max(F(p*p) for p in FR["primes"]),s)
    from math import factorial
    return k*factorial(k-1)*B**(k-1)*H**k


if __name__=="__main__":
    for n in (2,3,4,5,8):
        a=spectral_frame(n)
        print(n,len(a["frame"]),a["singleton_weight"],sector_inverse_bound(a))
