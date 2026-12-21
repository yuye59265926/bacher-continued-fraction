"""Cold replay of #836 with same-dir A359 and A358."""
from pathlib import Path
from runpy import run_path
from fractions import Fraction as F
from random import Random
from itertools import product
M=run_path(str(Path(__file__).with_name("t-tool-2026-collective-port-face.py")))
face,gram,eqg,fit,score,lim,dot=(M[k] for k in ("face","gram","eq_gram","simplex_fit","score","negligible_limit_counts","dot"))

def direct(G,w,delta):
    # Full grounded Dirichlet solve using coordinates in the direction basis,
    # no star-compression formula. Formal basis Gram handles the rational lift.
    w=tuple(F(x) if isinstance(x,int) else x for x in w)
    m=len(G);n=m+1;N=2*n+1
    ed=[(0,n),(0,n+1)]+[e for j in range(1,n) for e in ((0,j),(j,n+1+j))]
    B=[[F(0)]*n for _ in range(n+1)]
    B[0][0]=-1; B[1][0]=1
    for j in range(1,n):
        B[1+j][j]=2
    L=[[F(0)]*N for _ in range(N)]
    for z,(i,j) in zip(w,ed):
        L[i][i]+=z;L[j][j]+=z;L[i][j]-=z;L[j][i]-=z
    D=[L[i][:n]+[-sum(L[i][j+n]*B[j][v] for j in range(n+1)) for v in range(n)]
       +[F(i==j) for j in range(n)] for i in range(n)]
    det=F(1)
    for i in range(n):
        pivot=D[i][i]
        assert pivot!=0
        det*=pivot
        D[i]=[u/pivot for u in D[i]]
        for j in range(n):
            if j!=i and D[j][i]!=0:
                a=D[j][i]
                D[j]=[u-a*v for u,v in zip(D[j],D[i])]
    P=[row[n:2*n] for row in D]+B
    H=[row[2*n:] for row in D]
    lens=[];grad=[]
    for i,j in ed:
        z=[a-b for a,b in zip(P[i],P[j])]
        sq=z[0]*z[0]+sum(z[a+1]*G[a][b]*z[b+1] for a in range(m) for b in range(m))
        v=(H[i][i] if i<n else 0)+(H[j][j] if j<n else 0)
        if i<n and j<n:
            v-=2*H[i][j]
        lens.append(sq);grad.append(v+(1-delta)*sq-1)
    return det,sum(w)-(1-delta)*sum(a*b for a,b in zip(w,lens)),tuple(grad)

def sign(x):
    return x.sign() if hasattr(x,"sign") else int(x>0)-int(x<0)

tests=[
 (((1,0),(0,1)),()),
 (((1,0),(-1,0),(0,1)),(0,1)),
 (((1,0),(-1,0),(0,1),(0,-1)),(0,1,2,3)),
 (((1,0),(1,0),(-1,0),(0,1)),(0,1,2)),
 (((1,0),(-1,0),(F(3,5),F(4,5)),(-F(3,5),F(4,5))),(0,1)),
 (((1,0,0),(-1,0,0),(0,1,0),(0,0,1)),(0,1)),
 (((1,0),(0,1),(-F(3,5),-F(4,5))),(0,1,2))]
for V,S in tests:
    I,J,P,E,z=face(V)
    assert I==S and J==tuple(i for i in range(len(V)) if i not in S)
    assert sum(P)==bool(I)
    assert all(sum(P[i]*V[i][j] for i in I)==0 for j in range(len(V[0])))
    assert all(dot(z,V[i])==0 for i in I)
    assert all(dot(z,V[j])>0 for j in J)
assert lim(2,1)==(F(3,2),F(2,3),F(5,12),F(7,2))
assert lim(4,0)==(F(5,4),F(5,4),F(0),F(5))
assert lim(0,4)==(F(3),F(0),F(3,2),F(3))

total=opened=0
for m,d,s in product(range(2,8),(F(1,11),F(1,41),F(2,3)),(F(0),F(1,100),F(1,7),F(1))):
    w,o,t,det=fit(m,d,s)
    D,c,G=direct(eqg(m,s),w,d)
    assert D==det and c==m+1 and score(eqg(m,s),d,w)==(D,c)
    assert all(sign(x)>=0 for x in w) and all(sign(x)>0 for x in w[2:])
    assert all(sign(y)<=0 and (x==0 or y==0) for x,y in zip(w,G))
    assert (w[0]==w[1]==0)==o
    total+=1
    opened+=int(o and s>0)
assert fit(4,F(1,11),F(1,100))[1]
assert fit(4,F(1,11),F(1,60))[1]  # exact equality
assert not fit(4,F(1,11),F(1,50))[1]
assert not fit(3,F(1,11),F(1,10**6))[1]
rng=Random(836359)
others=0
for V,_ in tests:
    for rep in range(6):
        W=tuple(F(rng.randrange(1,25),rng.randrange(1,13)) for _ in range(2*len(V)+2))
        g=gram(V,F(rng.randrange(1,10),10))
        delta=F(rng.randrange(1,10),11)
        assert score(g,delta,W)==direct(g,W,delta)[:2]
        others+=1
print("PASS:",total,"exact simplex KKT windows,",opened,
      "root-open with positive definite Gram;",others,"unbalanced score cases;",len(tests),"exact faces")
