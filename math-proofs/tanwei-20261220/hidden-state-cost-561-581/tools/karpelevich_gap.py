"""Compile oscillatory renewal gaps from a stochastic spectral witness (#577).

All input arithmetic is rational. Complex values are pairs (real,imaginary).
Given P, its stationary weights pi and nonreal eigenpair (z,v), and
g[n+1] = R**n (A + Re(B*z**n)) + K*U**n,
construct the stationary renewal HMM with at most len(P)+2 states, under
A+min(K,0)>abs(B), 0<=U<R<1, and normalized nonnegative g[0].
No Karpelevich region membership search or floating-point eigenvalue test.
"""
from fractions import Fraction as F


def cadd(a,b):
    return a[0]+b[0],a[1]+b[1]


def cmul(a,b):
    return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]


def cscale(a,x):
    return x*a[0],x*a[1]


def norm2(a):
    return a[0]**2+a[1]**2


def cinv(a):
    u=norm2(a)
    if not u:
        raise ZeroDivisionError("complex zero")
    return a[0]/u,-a[1]/u


def _fracvec(x):
    return tuple(F(y) for y in x)


def reserve(A,B,K):
    """Exact strict reserve check, no square roots."""
    a=F(A)+min(F(0),F(K))
    B=_fracvec(B)
    return a>0 and a*a>norm2(B)


def _solve(M,b):
    n=len(M)
    rows=[list(row)+[x] for row,x in zip(M,b)]
    for j in range(n):
        i=next((i for i in range(j,n) if rows[i][j]),None)
        if i is None:
            raise ValueError("singular linear system")
        rows[j],rows[i]=rows[i],rows[j]
        f=rows[j][j]
        rows[j]=[x/f for x in rows[j]]
        for i in range(n):
            if i!=j and (f:=rows[i][j]):
                rows[i]=[a-f*b for a,b in zip(rows[i],rows[j])]
    return tuple(row[-1] for row in rows)


def eigen_witness(P,pi,z,v):
    """Validate P, a stationary distribution, and a supplied complex eigenvector."""
    P=tuple(_fracvec(row) for row in P)
    pi=_fracvec(pi)
    z=_fracvec(z)
    v=tuple(_fracvec(u) for u in v)
    n=len(P)
    if (not n or len(pi)!=n or len(v)!=n or len(z)!=2 or not z[1] or norm2(z)>1 or
            any(len(a)!=2 for a in v) or not max(map(norm2,v))):
        raise ValueError("expected nonzero witness with nonreal |z|<=1")
    if any(len(row)!=n or min(row)<0 or sum(row)!=1 for row in P):
        raise ValueError("not a row-stochastic matrix")
    if min(pi)<0 or sum(pi)!=1 or any(sum(pi[i]*P[i][j] for i in range(n))!=pi[j] for j in range(n)):
        raise ValueError("incorrect stationary weights")
    for i,row in enumerate(P):
        w=(sum(p*u[0] for p,u in zip(row,v)),sum(p*u[1] for p,u in zip(row,v)))
        if w!=cmul(z,v[i]):
            raise ValueError("incorrect eigenvector")
    j=max(range(n),key=lambda i:norm2(v[i]))
    v=tuple(cmul(u,cinv(v[j])) for u in v)
    return P,pi,z,v,j


def compile_gap(P,pi,z,v,R,U,A,B,K,g0=None):
    """Compile the supplied admissible gap spectral formula.

    Returns (stationary weights, row-stochastic matrix, deterministic labels).
    State 0 is the unique marker; other states emit zero. g0 can be omitted,
    in which case normalization fixes it; a negative gap-at-zero is rejected.
    """
    P,pi,z,v,j=eigen_witness(P,pi,z,v)
    R,U,A,K=map(F,(R,U,A,K))
    B=_fracvec(B)
    if len(B)!=2 or not 0<=U<R<1 or not reserve(A,B,K):
        raise ValueError("requires strict scalar reserve and 0<=U<R<1")
    G=cinv((1-R*z[0],-R*z[1]))
    mass=A/(1-R)+cmul(B,G)[0]+K/(1-U)
    if g0 is None:
        g0=1-mass
    g0=F(g0)
    if not 0<=g0<1 or mass+g0!=1:
        raise ValueError("wrong normalization")
    n=len(P)
    A0=A+min(F(0),K)
    M=[list(R*x for x in row) for row in P]
    out=[A0+cmul(B,a)[0] for a in v]
    H=[A0/(1-R)+cmul(cmul(B,a),G)[0] for a in v]
    start=[F(i==j) for i in range(n)]
    if K:
        for row in M:
            row.append(F(0))
        if K<0:
            M.append([(R-U)*p for p in pi]+[U])
            start.append(-K/A0)
            out.append(F(0))
            H.append((R-U)*A0/((1-R)*(1-U)))
        else:
            M.append([F(0)]*n+[U])
            start.append(F(1))
            out.append(K)
            H.append(K/(1-U))
        n+=1
    if min(H)<=0 or min(out)<0 or any(H[i]-sum(M[i][j]*H[j] for j in range(n))!=out[i]
                                     for i in range(n)):
        raise ArithmeticError("invalid absorption potential")
    beta=tuple(start[i]*H[i] for i in range(n))
    loss=tuple(out[i]/H[i] for i in range(n))
    T=tuple(tuple(M[i][j]*H[j]/H[i] for j in range(n)) for i in range(n))
    if sum(beta)!=1-g0 or any(sum(row)+d!=1 for row,d in zip(T,loss)):
        raise ArithmeticError("invalid renewal rows")
    y=_solve([[F(i==j)-T[j][i] for j in range(n)] for i in range(n)],beta)
    denom=1+sum(y)
    Pout=((g0,)+beta,)+tuple((d,)+row for d,row in zip(loss,T))
    piout=(1/denom,)+tuple(x/denom for x in y)
    return piout,Pout,(1,)+(0,)*n


def periodic_lower(q,r=1,deterministic=False):
    """Spectral lower bound for an ergodic binary law as in Theorem 2.

    q is the primitive positive-imaginary or negative-imaginary peripheral
    angle order; r counts distinct nonzero active poles strictly inside the
    inverse-pole peripheral circle. These hypotheses are caller-supplied.
    """
    if type(q)!=int or q<3 or type(r)!=int or r<0:
        raise ValueError("expected q>=3 and r>=0")
    if deterministic:
        return q+r+1
    return q+r+int(0<r<q)


def main():
    P=[[F((j-i)%4==1) for j in range(4)] for i in range(4)]
    pi=[F(1,4)]*4
    v=[(1,0),(0,1),(-1,0),(0,-1)]
    out=compile_gap(P,pi,(0,1),v,F(1,4),F(1,8),F(1,3),(F(1,12),F(1,24)),-F(1,12))
    print("stationary states",len(out[0]),"periodic lower",periodic_lower(4),"zero-gap",out[1][0][0])


if __name__=="__main__":
    main()
