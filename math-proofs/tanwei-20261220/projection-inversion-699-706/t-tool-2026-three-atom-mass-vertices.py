"""A225: exact common-marginal vertex patterns for three-by-three couplings.
Uses rational arrangement vertices; no optimization package, no floating.
"""
from fractions import Fraction as Q
from itertools import combinations

L=(((1,0,0,0),0),((0,1,0,0),0),((-1,-1,0,0),1))
R=(((0,0,1,0),0),((0,0,0,1),0),((0,0,-1,-1),1))


def canonical(row,b):
    v=next(x for x in row if x)
    return tuple(Q(x,v) for x in row)+(Q(b,v),)


def arrangement():
    D={}
    for name,F in [('a',L),('b',R)]:
        for i,(r,c) in enumerate(F):
            D[canonical(r,-c)]=('zero',name,i)
    for i,(r,c) in enumerate(L):
        for j,(s,d) in enumerate(R):
            D[canonical(tuple(x-y for x,y in zip(r,s)),d-c)]=('equal',i,j)
            D[canonical(tuple(x+y for x,y in zip(r,s)),1-c-d)]=('complement',i,j)
    return D


def solve(rows):
    A=[list(map(Q,row)) for row in rows]
    n=len(A)
    for j in range(n):
        i=next((i for i in range(j,n) if A[i][j]),None)
        if i is None:
            return None
        A[i],A[j]=A[j],A[i]
        p=A[j][j]
        A[j]=[x/p for x in A[j]]
        for i in range(n):
            if i!=j and A[i][j]:
                q=A[i][j]
                A[i]=[x-q*y for x,y in zip(A[i],A[j])]
    return tuple(row[-1] for row in A)


def mass(x):
    return (x[0],x[1],1-x[0]-x[1]),(x[2],x[3],1-x[2]-x[3])


def types(a,b):
    return tuple(sorted((tuple(sorted(a)),tuple(sorted(b)))))


def catalogue():
    D=arrangement(); out={}; vertices={}
    for rows in combinations(D,4):
        x=solve(rows)
        if x is None:
            continue
        a,b=mass(x)
        if min(a+b)<0:
            continue
        labels=tuple(D[row] for row in rows)
        vertices.setdefault(x,labels)
        out.setdefault(types(a,b),(a,b,labels))
    return out,vertices


def order_for(label):
    if label[0]=='zero':
        return None
    kind,i,j=label
    left=(i,)+tuple(k for k in range(3) if k!=i)
    rem=tuple(k for k in range(3) if k!=j)
    right=(j,)+rem if kind=='equal' else rem+(j,)
    return left,right


def monotone(a,b,O):
    A=list(map(Q,a));B=list(map(Q,b));I,J=O
    U=[[Q(0)]*3 for i in range(3)]
    i=j=0
    while i<3 and j<3:
        p,q=I[i],J[j]
        z=min(A[p],B[q]);U[p][q]+=z
        A[p]-=z;B[q]-=z
        if not A[p]:
            i+=1
        if not B[q]:
            j+=1
    return tuple(tuple(row) for row in U)


def realization(a,b,labels):
    order=[order_for(L) for L in labels if L[0]!='zero']
    if not order:
        order=[((0,1,2),(0,1,2))]
    P=[tuple(I.index(i) for I,J in order) for i in range(3)]
    R=[tuple(J.index(i) for I,J in order) for i in range(3)]
    return P,R,tuple(monotone(a,b,O) for O in order)


FIFTH_LABELS=(('complement',0,0),('complement',0,1),('equal',1,2),('equal',2,2))


def squared_coordinate_cost(a,b,labels=FIFTH_LABELS):
    P,R,C=realization(a,b,labels)
    return sum(U[i][j]*(P[i][h]-R[j][h])**2 for h,U in enumerate(C)
               for i in range(3) for j in range(3))


def counting_layers(cap):
    for n in range(1,cap+1):
        comp=[(Q(i,n),Q(j,n),Q(n-i-j,n)) for i in range(n+1)
              for j in range(n-i+1)]
        for a in comp:
            for b in comp:
                yield a,b


def fifth_dual(a,b):
    return -6+8*a[0]+2*a[1]+2*b[0]+4*b[1]


if __name__=="__main__":
    C,V=catalogue()
    print("exact ordered arrangement vertices:",len(V))
    for A in sorted(C):
        print(A)
    print('fifth profile exact coordinate cost:',squared_coordinate_cost((Q(3,5),Q(1,5),Q(1,5)),(Q(2,5),Q(2,5),Q(1,5))))
