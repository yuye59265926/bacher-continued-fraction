"""A226: three fixed planar sorting directions force Fibonacci masses.
Exact integers/Fractions, no solver dependency. The obstruction concerns
simultaneously preserving projected transport costs, not the optimal
Wasserstein stability constant of a direction set.
"""
from fractions import Fraction as Q


def fibonacci(n):
    x,y=0,1
    for _ in range(n):
        x,y=y,x+y
    return x


def flatten(groups):
    return tuple(x for g in groups for x in g)


def recurrence_groups(n,odd):
    L=[];R=[]
    if not odd:
        L.append((0,));R.append((1,)) # seed equality a_1=b_2
    for i in range(0 if odd else 1,n-2,2):
        L.append((i,i+1));R.append((i+2,))
    L.append(tuple(i for i in range(n) if i not in flatten(L)))
    R.append(tuple(i for i in range(n) if i not in flatten(R)))
    return tuple(L),tuple(R)


def fibonacci_case(n):
    if n<3:
        raise ValueError("use n>=3")
    B,C=recurrence_groups(n,True),recurrence_groups(n,False)
    O2=flatten(B[1]);O3=flatten(C[1])
    P=tuple((n*O3.index(i),n*n*i) for i in range(n))
    R=tuple((n*O3.index(i),O2.index(i)) for i in range(n))
    A=tuple((i,) for i in O3)
    S=fibonacci(n+2)-1
    weights=tuple(Q(fibonacci(i+1),S) for i in range(n))
    return P,R,weights,((A,A),B,C)


def cycle_case(n):
    if n<1:
        raise ValueError("positive n required")
    return tuple((i,i) for i in range(n)),tuple((j,(j-1)%n) for j in range(n))


def project(P,j):
    return tuple((x,y,x+y)[j] for x,y in P)


def sorted_plan(a,b,x,y):
    A=list(map(Q,a));B=list(map(Q,b));n=len(a);m=len(b)
    X=sorted(range(n),key=x.__getitem__)
    Y=sorted(range(m),key=y.__getitem__)
    G=[[Q(0)]*m for _ in range(n)];i=j=0
    while i<n and j<m:
        u,v=X[i],Y[j];z=min(A[u],B[v]);G[u][v]+=z
        A[u]-=z;B[v]-=z
        if not A[u]:i+=1
        if not B[v]:j+=1
    return G


def cut_pairs(groups):
    for L,R in groups:
        yield tuple((flatten(L[:j]),flatten(R[:j])) for j in range(1,len(L)))


def gap_certificate(a,b,groups):
    """Sum of absolute cut imbalances for one prospective common layer."""
    return sum(abs(sum(a[i] for i in I)-sum(b[j] for j in J))
               for family in cut_pairs(groups) for I,J in family)


def coordinate_cost(P,R,a,b):
    total=Q(0)
    for j in range(3):
        x,y=project(P,j),project(R,j)
        G=sorted_plan(a,b,x,y)
        total+=sum(G[i][k]*(x[i]-y[k])**2 for i in range(len(a)) for k in range(len(b)))
    return total


if __name__=="__main__":
    for n in (3,4,5,10):
        _,_,w,G=fibonacci_case(n)
        print(n,"least equal-count denominator",fibonacci(n+2)-1,"true cut imbalance",gap_certificate(w,w,G))
