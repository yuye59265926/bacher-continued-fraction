"""A306: monomer fugacity on the uniform even cyclic 2-row ladder.
Exact four-state transfer, winding eigenvalue and low-fugacity coefficient.
Polynomial/rational computations use the standard library only.
"""
from fractions import Fraction as F


def mat(t):
    t=F(t)
    if t<0:
        raise ValueError("nonnegative monomer fugacity required")
    return ((1+t*t,t,t,1),(t,0,1,0),(t,1,0,0),(1,0,0,0))


def mm(A,B):
    return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(4))
                       for j in range(4)) for i in range(4))


def ma(A,B):
    return tuple(tuple(A[i][j]+B[i][j] for j in range(4)) for i in range(4))


def trace(A):
    return sum(A[i][i] for i in range(4))


def slot(A):
    return F(sum(A[i][j] for i in (1,2) for j in (1,2)),2)


ID=tuple(tuple(int(i==j) for j in range(4)) for i in range(4))
ZERO=tuple((0,)*4 for i in range(4))


def winding_mode(L,t):
    """Exact physical Z, winding eigenvalue, and one-edge/vertex marginals."""
    if L<4 or L%2:
        raise ValueError("even circumference L >= 4 required")
    t=F(t)
    T=mat(t); A=ID
    s=F(1)
    for k in range(1,L):
        A=mm(A,T)
        s+=2*slot(A)
    penultimate=A
    A=mm(A,T)
    s+=slot(A)
    Z=trace(A)
    D=((2*t,1,1,0),(1,0,0,0),(1,0,0,0),(0,0,0,0))
    return {"partition":Z,"winding_eigenvalue":s/(2*Z),
            "vertical":penultimate[0][0]/Z,
            "horizontal":(A[1][1]+A[3][3])/Z,
            "monomer":t*trace(mm(D,penultimate))/(2*Z)}


def coefficient_t2(L):
    """Exact coefficient of t^2 at the perfect point, along this eigenmode."""
    if L<4 or L%2:
        raise ValueError("even circumference L >=4 required")
    C=(mat(0),((0,1,1,0),(1,0,0,0),(1,0,0,0),(0,0,0,0)),
       ((1,0,0,0),(0,0,0,0),(0,0,0,0),(0,0,0,0)))
    A=(ID,ZERO,ZERO)
    S=[F(1),F(0),F(0)]
    for i in range(1,L+1):
        nextA=[]
        for k in range(3):
            q=ZERO
            for j in range(k+1):
                q=ma(q,mm(A[j],C[k-j]))
            nextA.append(q)
        A=tuple(nextA)
        for k in range(3):
            S[k]+=(1 if i==L else 2)*slot(A[k])
    Z0,Z1,Z2=map(trace,A)
    assert S[1]==Z1==0
    return S[2]/(2*Z0)-S[0]*Z2/(2*Z0**2)


def ladder_edges(L):
    if L<4 or L%2:
        raise ValueError("even circumference L >=4 required")
    E=tuple((i,(i+1)%L) for i in range(L))
    return E+tuple((i+L,j+L) for i,j in E)+tuple((i,L+i) for i in range(L))
