"""A346: exact cycle formula and certified rational enclosures.

Uniform square joint table P, normalized M=mP. A degree-two zero mask is a
set of bipartite cycles. This tool returns intervals enclosing entries of
an EXACT optimizer, not a single approximately doubly stochastic table.
Exact symbolic formulas are in #823. Python standard library only.
"""
from fractions import Fraction as F
from functools import lru_cache


def cycle_partition(m,zeros):
    """Return row/column cycles: local row i has zeros at columns i and i+1."""
    R=[set() for _ in range(m)]
    C=[set() for _ in range(m)]
    for i,j in zeros:
        if not (isinstance(i,int) and isinstance(j,int) and 0<=i<m and 0<=j<m) or j in R[i]:
            raise ValueError("invalid zero cell")
        R[i].add(j)
        C[j].add(i)
    if m<3 or any(len(S)!=2 for S in R+C):
        raise ValueError("exactly two zeros per row and column required")
    rest=set(range(m))
    out=[]
    while rest:
        x=min(rest)
        i=x
        y=min(R[x])
        j=y
        X=[]
        Y=[]
        while True:
            X.append(i)
            Y.append(j)
            rest.remove(i)
            k,=R[i]-{j}
            z,=C[k]-{i}
            if z==x:
                assert k==y
                break
            i,j=z,k
        out.append((tuple(X),tuple(Y)))
    return tuple(out)


def best_cycles(m):
    if not isinstance(m,int) or m<3:
        raise ValueError("cannot put 2m true zeros in a positive-margin m<3 square")
    if m in (4,7):
        return (m,)
    if m%3==0:
        return (3,)*(m//3)
    if m%3==2:
        return (5,)+(3,)*((m-5)//3)
    return (5,5)+(3,)*((m-10)//3)


def box(x):
    x=F(x)
    return x,x


def add(X,Y):
    return X[0]+Y[0],X[1]+Y[1]


def neg(X):
    return -X[1],-X[0]


def sub(X,Y):
    return add(X,neg(Y))


def mul(X,Y):
    S=[a*b for a in X for b in Y]
    return min(S),max(S)


def div(X,Y):
    if Y[0]<=0<=Y[1]:
        raise ValueError("interval denominator crosses zero")
    return mul(X,(1/Y[1],1/Y[0]))


def add_alt(x,tol,cosine=False):
    """Rational sin/cos bounds at exact 0<=x<=pi/2+tiny."""
    term=F(1) if cosine else x
    n=0
    total=term
    q=x*x
    h=0 if cosine else 1
    while True:
        z=-term*q/((h+2*n+1)*(h+2*n+2))
        if abs(z)<=tol:
            return min(total,total+z),max(total,total+z)
        total+=z
        term=z
        n+=1


def atan_inv(q,tol):
    x=F(1,q)
    n=0
    term=x
    total=x
    while True:
        z=-term*x*x*(2*n+1)/(2*n+3)
        if abs(z)<=tol:
            return min(total,total+z),max(total,total+z)
        total+=z
        term=z
        n+=1


def outward(X,bits):
    d=1<<bits
    a,b=X
    lo=(a.numerator*d)//a.denominator
    hi=-((-b.numerator*d)//b.denominator)
    return F(lo,d),F(hi,d)


@lru_cache(None)
def pi_box(bits):
    h=F(1,1<<(bits+10))
    return outward(sub(mul(box(16),atan_inv(5,h)),mul(box(4),atan_inv(239,h))),bits)


@lru_cache(None)
def kernel_box(l,j,bits=40):
    """Certifies Q_l[0,j] for the partial polar matrix of I+shift."""
    j%=l
    if l==2:
        return box(F(1,2))
    if l==3:
        return box(F(2,3) if j in (0,1) else -F(1,3))
    d=2*j-1
    u=abs(d)
    k=min(u,2*l-u)
    b=bits+4*l.bit_length()+20
    h=F(1,1<<b)
    t0,t1=mul(pi_box(b),box(F(k,2*l)))
    sign=1 if j%2 else -1
    if j==0:
        sign=-sign
    if l%2==0 and u>l:
        sign=-sign
    if k==l:
        S=box(1)
        K=box(0)
    else:
        S=(add_alt(t0,h)[0],add_alt(t1,h)[1])
        K=(add_alt(t1,h,True)[0],add_alt(t0,h,True)[1])
    N=box(sign) if l%2 else mul(box(sign),K)
    return outward(div(N,mul(box(l),S)),bits)


def bottleneck(lengths):
    L=tuple(lengths)
    E=tuple(l for l in L if l%2==0)
    return min(E) if E else max(L)


def rho_box(lengths,bits=40):
    L=tuple(lengths)
    if not L or any(not isinstance(l,int) or l<2 for l in L) or sum(L)<3:
        raise ValueError("cycle lengths require at least three rows")
    m=sum(L)
    b=bits+12
    Z=kernel_box(bottleneck(L),0,b)
    return outward(div(box(1),sub(mul(box(m),Z),box(1))),bits)


def table_box(lengths,bits=32):
    """Rational enclosures for normalized M=mP, in canonical block order."""
    L=tuple(lengths)
    if not L or any(not isinstance(l,int) or l<2 for l in L):
        raise ValueError("invalid cycle lengths")
    m=sum(L)
    u=bits+3*m.bit_length()+20
    T=mul(box(m),rho_box(L,u))
    cross=outward(div(add(box(1),div(T,box(m))),box(m)),bits)
    M=[[cross]*m for _ in range(m)]
    p=0
    for l in L:
        mu=neg(mul(T,box(F(1,l)-F(1,m))))
        h=add(box(1),mu)
        if l==2:
            coeff=[box(0),box(0)]
        else:
            tau=kernel_box(l,0,u)
            a=div(h,sub(tau,box(F(1,l))))
            coeff=[box(0),box(0)]+[
                outward(div(sub(h,mul(a,sub(kernel_box(l,j,u),box(F(1,l))))),box(m)),bits)
                for j in range(2,l)]
        for i in range(l):
            for j in range(l):
                M[p+i][p+j]=coeff[(j-i)%l]
        p+=l
    return tuple(map(tuple,M))

def complete_box(m,zeros,bits=32):
    """Optimal rho enclosure plus entry enclosures in the input mask's labels."""
    P=cycle_partition(m,zeros)
    L=tuple(len(x) for x,y in P)
    X=[i for u,v in P for i in u]
    Y=[j for u,v in P for j in v]
    D=table_box(L,bits)
    M=[[None]*m for _ in range(m)]
    for u in range(m):
        for v in range(m):
            M[X[u]][Y[v]]=D[u][v]
    return rho_box(L,bits),tuple(map(tuple,M))
