"""A224: exact two-atom forced-transport and phase-frame bounds.

The Euclidean W2 constant is obtained from all real-frame bipartitions.
Rational Gram enclosures use positive-definiteness, not floating roots.
"""
from fractions import Fraction as Q
from itertools import combinations


def dot(a,b):
    return sum((x*y for x,y in zip(a,b)),Q(0))


def forced_block(a,b):
    """First masses a,b; returns residual Dirac block and mass of balanced part."""
    a,b=Q(a),Q(b)
    if not (0<=a<=1 and 0<=b<=1):
        raise ValueError("masses must lie in [0,1]")
    M=min(a,1-a,b,1-b)
    A=[a-M,1-a-M];B=[b-M,1-b-M]
    G=[Q(0)]*4
    for i in range(2):
        for j in range(2):
            z=min(A[i],B[j]);G[2*i+j]=z
            A[i]-=z;B[j]-=z
    return tuple(G),2*M


def w2_square(X,Y,a,b):
    if len(X)!=2 or len(Y)!=2 or any(len(z)!=len(X[0]) for z in (*X,*Y)):
        raise ValueError('two labels per side in the same space required')
    G,M=forced_block(a,b)
    D=[sum((Q(u)-Q(v))**2 for u,v in zip(x,y)) for x in X for y in Y]
    if len(D)!=4:
        raise ValueError("two labels per side required")
    return dot(G,D)+M*min(D[0]+D[3],D[1]+D[2])/2


def rref(A,d):
    M=[list(map(Q,row)) for row in A]
    piv=[]; i=0
    for j in range(d):
        k=next((k for k in range(i,len(M)) if M[k][j]),None)
        if k is None:
            continue
        M[i],M[k]=M[k],M[i]
        a=M[i][j];M[i]=[x/a for x in M[i]]
        for k in range(len(M)):
            if i!=k and M[k][j]:
                f=M[k][j]
                M[k]=[x-f*y for x,y in zip(M[k],M[i])]
        piv.append(j);i+=1
    return M,piv


def det(A):
    M=[list(map(Q,row)) for row in A]; v=Q(1);d=len(M)
    for i in range(d):
        k=next((k for k in range(i,d) if M[k][i]),None)
        if k is None:
            return Q(0)
        if k!=i:
            M[i],M[k]=M[k],M[i];v=-v
        a=M[i][i];v*=a
        for k in range(i+1,d):
            b=M[k][i]/a
            M[k]=[x-b*y for x,y in zip(M[k],M[i])]
    return v


def gram(A,d):
    return [[sum((Q(row[i])*Q(row[j]) for row in A),Q(0)) for j in range(d)] for i in range(d)]


def positive(G,v):
    S=[[a-v*int(i==j) for j,a in enumerate(row)] for i,row in enumerate(G)]
    return all(det([r[:k] for r in S[:k]])>0 for k in range(1,len(G)+1))


def smallest_gram(A,d,steps=40):
    G=gram(A,d)
    if not positive(G,Q(0)):
        return Q(0),Q(0)
    a=Q(0);b=min(G[i][i] for i in range(d))
    for _ in range(steps):
        q=(a+b)/2
        if positive(G,q):
            a=q
        else:
            b=q
    return a,b


def stability_square_bracket(A,steps=32):
    """Enclose sigma_star^2, i.e. reciprocal optimal weighted W2 constant^2."""
    if not A or not A[0] or any(len(row)!=len(A[0]) for row in A):
        raise ValueError("nonempty rectangular frame required")
    d=len(A[0]);m=len(A);mask=(1<<m)-1
    B=[smallest_gram([A[i] for i in range(m) if k>>i&1],d,steps) for k in range(mask+1)]
    return tuple(min(B[k][j]+B[mask^k][j] for k in range(mask+1)) for j in range(2))


def separating_partition(A):
    d=len(A[0]);m=len(A)
    for k in range(1<<m):
        I=[A[i] for i in range(m) if k>>i&1]
        J=[A[i] for i in range(m) if not (k>>i&1)]
        R,P=rref(I,d);S,T=rref(J,d)
        if len(P)==d or len(T)==d:
            continue
        def null(U,H):
            j=next(j for j in range(d) if j not in H)
            v=[Q(0)]*d;v[j]=Q(1)
            for i,h in enumerate(H):
                v[h]=-U[i][j]
            return v
        u,v=null(R,P),null(S,T)
        x=tuple((a+b)/2 for a,b in zip(u,v))
        y=tuple((b-a)/2 for a,b in zip(u,v))
        return k,(x,tuple(-z for z in x)),(y,tuple(-z for z in y))
    return None


if __name__=="__main__":
    A=((1,0,0),(0,1,0),(0,0,1),(1,1,1),(1,2,3))
    print("squared inverse optimal constant bracket:",stability_square_bracket(A,30))
    print("real collision with four of the rows:",separating_partition(A[:-1]))
