"""Cold replay of #834/A357. Same directory as t-tool-2026-dyadic-port-barrier.py."""
from pathlib import Path
from runpy import run_path
from fractions import Fraction as Q
from math import log
from random import Random
m=run_path(str(Path(__file__).with_name("t-tool-2026-dyadic-port-barrier.py")))
profile,geometry,gr,value,br,lc=(m[k] for k in ("profile","geometry","grounded_data",
    "value_gradient","dyadic_bracket","limit_constants"))

def direct(p,w):
    # Construct graph from its rule separately; evaluate by eliminating the
    # full boundary-value problem, not via the equilibrium-defect formula.
    n=len(p)
    edges=[(0,n),(0,n+1)]
    for v in range(1,n):
        edges += [(p[v],v),(v,n+1+v)]
    q=[[Q(0)]*n for _ in range(n)]
    for v in range(1,n):
        q[v]=q[p[v]][:]
        q[v][v]+=1
    B=[[Q(-1)]+[Q(0)]*(n-1),[Q(1)]+[Q(0)]*(n-1)]
    for v in range(1,n):
        B.append(q[v][:])
        B[-1][v]+=1
    L=[[Q(0)]*(2*n+1) for _ in range(2*n+1)]
    for k,(i,j) in enumerate(edges):
        L[i][i]+=w[k];L[j][j]+=w[k];L[i][j]-=w[k];L[j][i]-=w[k]
    a=[L[i][:n]+[-sum(L[i][n+j]*B[j][k] for j in range(n+1))
                  for k in range(n)]+[Q(i==j) for j in range(n)] for i in range(n)]
    det=Q(1)
    for i in range(n):
        k=a[i][i]
        assert k>0
        det*=k
        a[i]=[x/k for x in a[i]]
        for j in range(n):
            if j!=i:
                s=a[j][i]
                a[j]=[x-s*y for x,y in zip(a[j],a[i])]
    H=[r[n:2*n] for r in a]+B
    W=[r[2*n:] for r in a]+[[Q(0)]*n for _ in B]
    lens=[sum((a-b)**2 for a,b in zip(H[i],H[j])) for i,j in edges]
    var=[(W[i][i] if i<n else 0)+(W[j][j] if j<n else 0)
         -(2*W[i][j] if i<n and j<n else 0) for i,j in edges]
    return det,sum(w0*d for w0,d in zip(w,lens)),lens,var,q+B,edges

rng=Random(357834)
count=0
for n in range(1,8):
    for repeat in range(5):
        p=(-1,)+tuple(rng.randrange(i) for i in range(1,n))
        w=tuple(Q(rng.randrange(1,18),rng.randrange(1,11)) for _ in range(2*n))
        delta=Q(rng.randrange(1,9),11)
        det,ell,lens,var,z,ed=direct(p,w)
        edges,q=geometry(p)
        assert tuple(ed)==edges and tuple(map(tuple,z))==q
        assert all(sum((a-b)**2 for a,b in zip(q[i],q[j]))==1 for i,j in edges)
        d,c,g=value(p,delta,w)
        assert d==det and c==sum(w)-(1-delta)*ell
        assert g==tuple(a+(1-delta)*b-1 for a,b in zip(var,lens))
        assert sum(a*b for a,b in zip(w,g))==n-c
        _,force=gr(p,[1,1]+[0]*(2*n-2))
        assert not any(x for row in force for x in row)
        if n>1:
            _,force=gr(p,[1]*4+[0]*(2*n-4))
            assert force[0][1]==-1
        count+=1
assert profile((-1,0))[2:]==(Q(3,2),1)
assert profile((-1,0,1))[2]==Q(7,4)
assert profile((-1,0,0))[2]==2
assert profile((-1,0,1,2,3,4))[2]==Q(63,32)

cases=[(-1,),(-1,0),(-1,0,1),(-1,0,0),(-1,0,0,1,1),(-1,0,1,2,3,4)]
gs=[]
for p in cases:
    low=br(p,12)
    high=br(p,40)
    target=float(lc(p)[1])
    f=log(high["normalized_det"])-float(high["cost"])
    assert abs(f-target)<1e-8,(p,f,target)
    assert high["gap"]<Q(1,1000),(p,high["gap"])
    assert high["gap"]<low["gap"] or len(p)==1
    gs.append(float(high["gap"]))
# Root only: exact max f=log(1/delta)-1, same total and symmetric arms.
q=br((-1,),18)
assert q["normalized_det"]==1 and q["cost"]==1 and q["gap"]==0
print("PASS:",count,"exact direct Dirichlet cases;",len(cases),
      "finite objective brackets; max gap %.4g"%max(gs))
