"""Author replay for #624/A147. Python standard library only."""
from itertools import combinations, permutations, product
from fractions import Fraction as F
from random import Random
from quota_compound_certificate import Q, determinant, matrix, witness

Z=[Q((1,0)),Q((0,1)),Q((-1,1)),Q((-1,0)),Q((0,-1)),Q((1,-1))]
T=matrix([[0,1,1,1],[1,0,1,Z[1]],[1,Z[1],0,1],[1,1,Z[5],0]])
T2=list(combinations(range(4),2))
P4=[(p,(-1)**sum(p[i]>p[j] for i,j in T2)) for p in permutations(range(4))]

def product_q(v):
    h=Q(1)
    for x in v:h=h*x
    return h

def laplace(T,I,J):
    if not I:return Q(1)
    return sum((-1)**k*Q(T[I[0]][j])*laplace(T,I[1:],J[:k]+J[k+1:]) for k,j in enumerate(J))

def verify_one(T,z):
    I,K=z["rows"];J,L=z["columns"]
    w=tuple(laplace(T,d,e).norm() for d,e in ((I,J),(I,L),(K,J),(K,L)))
    assert w==z["weights"] and w[0]*w[3]!=w[1]*w[2]

def mul(A,B):
    Bt=list(zip(*B))
    return tuple(tuple(sum(x*y for x,y in zip(row,col)) for col in Bt) for row in A)

def star(A):
    return tuple(tuple(x.conj() for x in row) for row in zip(*A))

def inverse(A):
    n=len(A)
    X=[list(row)+[Q(i==j) for j in range(n)] for i,row in enumerate(A)]
    for j in range(n):
        k=next(k for k in range(j,n) if X[k][j])
        X[j],X[k]=X[k],X[j]
        p=X[j][j];X[j]=[x/p for x in X[j]]
        for k in range(n):
            if k!=j:
                p=X[k][j];X[k]=[x-p*y for x,y in zip(X[k],X[j])]
    return tuple(tuple(row[n:]) for row in X)

def sector_marginals(T,m):
    r,c=len(T),len(T[0])
    A=tuple(combinations(range(r),m));B=tuple(combinations(range(c),m))
    h=[[laplace(T,I,J).norm() for J in B] for I in A]
    return tuple(map(sum,h)),tuple(map(sum,zip(*h)))

def phase_gauge_sweep():
    free=[(1,2),(1,3),(2,1),(2,3),(3,2)]
    flat=invertible=real_flat=real_invertible=0
    for a in product(range(6),repeat=len(free)):
        E=[[None if i==j else 0 for j in range(4)] for i in range(4)]
        for (i,j),e in zip(free,a):E[i][j]=e
        if not all((E[i][k]+E[j][l]-E[i][l]-E[j][k])%6 in (1,5)
                   for i,j in T2
                   for k,l in [tuple(q for q in range(4) if q not in (i,j))]):
            continue
        flat+=1
        is_real=all(e%3==0 for e in a)
        real_flat+=is_real
        d=sum(s*Z[sum(E[i][p[i]] for i in range(4))%6] for p,s in P4
              if all(p[i]!=i for i in range(4)))
        invertible+=bool(d)
        real_invertible+=bool(d) and is_real
    return flat,invertible,real_flat,real_invertible

def main():
    assert determinant(T)==Q(-3)
    assert all(laplace(T,I,J).norm()==1 for I in T2 for J in T2)
    assert witness(T,2) is None
    assert witness(((1,1),(1,-1)),1) is None
    # Commute a unitary Cayley rotation with T*T; both side Grams stay fixed.
    S=mul(star(T),T);eta=Q((-1,2))
    plus=tuple(tuple(Q(i==j)+eta*S[i][j] for j in range(4)) for i in range(4))
    minus=tuple(tuple(Q(i==j)-eta*S[i][j] for j in range(4)) for i in range(4))
    U=mul(plus,inverse(minus));R=mul(T,U)
    assert mul(star(R),R)==S and mul(R,star(R))==mul(T,star(T))
    assert all(R[0])
    bad=witness(R,2);assert bad
    verify_one(R,bad)
    for m in range(5):assert sector_marginals(T,m)==sector_marginals(R,m)
    assert bad["weights"][0]==F(2017,7081)
    # Clones/zeros may extend the exceptional core; a non-clone cannot.
    G=[list(row)+[Q(0),Q((1,1))*row[0]] for row in T]
    G+=[[Q(0)]*6,[Q(-4)*q for q in G[2]]]
    assert witness(G,2) is None
    H=[list(row) for row in T]+[[1,1,1,1]]
    w=witness(H,2);assert w;verify_one(H,w)
    K=[list(row)+[1] for row in T]
    w=witness(K,2);assert w;verify_one(K,w)
    # Generic exact local certificates in different dimensions and fields.
    rng=Random(624);num=0
    for m in range(2,6):
        for q in range(8):
            s=m+2+(q%2);X=[]
            for i in range(s):
                X.append([Q((rng.randint(-3,3)+13*(i==j),
                             rng.randint(-2,2)*(q%2))) for j in range(s+1)])
            assert determinant([x[:s] for x in X])
            w=witness(X,m);assert w;verify_one(X,w);num+=1
    gauge=phase_gauge_sweep()
    assert gauge==(22,12,0,0),gauge
    print("rank-4 independent, and equal-Gram dependent:",bad)
    print("unit-weight sixth-root fixed-gauge scans: 7776, flat/invertible =",gauge[:2])
    print(f"36 exact flat minors; {num+3} independent Laplace-verifiable certificates; 5 equal-marginal quotas; clone/zero control")

if __name__=="__main__":main()
