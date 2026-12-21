"""Author cold replay #863; only adjacent A386 and Python standard library."""
from fractions import Fraction as Q
from pathlib import Path
import runpy,random
A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-quadratic-patch-certificate.py")))
solve,harvest,bands,tensor,sub,norm=(A[k] for k in
    ("dirichlet","harvest","band_weights","tensor_bands","sub","norm2"))
def plus(a,b):
    return tuple(x+y for x,y in zip(a,b,strict=True))
def mul(t,a):
    return tuple(t*x for x in a)
zero=(Q(0),Q(0)); U=((Q(1),Q(0)),(Q(-1,2),Q(1,2)),(Q(-1,2),Q(-1,2)))

def cycle_positions(n):
    assert n%6==0
    r=[mul((-1)**(i%2),U[i%3]) for i in range(n)]
    Y=[zero]
    for v in r:
        Y.append(plus(Y[-1],v))
    assert Y[-1]==zero
    return Y[:-1],[sub(r[i-1],r[i]) for i in range(n)]

def ring(n,lam):
    Y,side=cycle_positions(n)
    pin={n+i:mul(lam,plus(Y[i],side[i])) for i in range(n)}
    layout={i:mul(lam,p) for i,p in enumerate(Y)}|pin
    edges=[(i,(i+1)%n,1,1) for i in range(n)]+[(i,i+n,1,1) for i in range(n)]
    dep={i:min(i,n-i) for i in range(n)}
    dep|={i+n:dep[i]+1 for i in range(n)}
    return edges,pin,(1,3),layout,lam*lam,dep

def product(lam):
    n=6
    V,F=cycle_positions(n)
    P={};Y={};edges=[];X={}
    for i in range(n):
        for j in range(n):
            u=(i,j,0); a=(i,j,1); b=(i,j,2)
            Y[u]=mul(lam,V[i]+V[j])
            P[a]=mul(lam,plus(V[i],F[i])+V[j])
            P[b]=mul(lam,V[i]+plus(V[j],F[j]))
            edges += [(u,((i+1)%n,j,0),1,1),(u,(i,(j+1)%n,0),1,1),(u,a,1,1),(u,b,1,1)]
            h=(min(i,n-i),min(j,n-j))
            X[u]=h;X[a]=(h[0]+1,h[1]);X[b]=(h[0],h[1]+1)
    return edges,P,(1,3,1,3),Y|P,lam*lam,X

def tree(depth,lam):
    Y={():zero};E=[];dep={():0}
    for k in range(depth):
        for v in list(Y):
            if len(v)!=k:
                continue
            for c,w in enumerate(U):
                if v and c==v[-1]:
                    continue
                u=v+(c,)
                Y[u]=plus(Y[v],mul(lam*(-1)**(k%2),w))
                dep[u]=k+1
                E.append((u,v,1,1))
    P={v:y for v,y in Y.items() if len(v)==depth}
    return E,P,(1,3),Y,lam*lam,dep

def arbitrary(seed,lam):
    rng=random.Random(37+seed)
    n=7+seed%8
    domain=list(range(n))
    P={u:(rng.randint(-70,70),rng.randint(-43,43))
       for u in rng.sample(domain,3)}
    metric=(1,2)
    pairs={(u,u+1) for u in range(n-1)}
    pairs.update(tuple(sorted(rng.sample(domain,2))) for _ in range(n+3))
    w=[(u,v,Q(rng.randint(1,17),rng.randint(1,17))) for u,v in sorted(pairs)]
    e,H=solve(domain,w,P,metric)
    E=[]
    for u,v,c in w:
        d=norm(sub(H[u],H[v]),metric)
        E.append((u,v,d/(lam*lam) if d else Q(1),c if d else Q(0)))
    return E,P,metric,H,lam*lam,{u:rng.randint(-4,6) for u in domain}

def audit(E,P,d,Y,lam2,X,L,tens=False):
    weights=(tensor if tens else bands)(X,L)
    C=harvest(E,P,d,weights,Y,lam2)
    gamma=C["max_gradient2"]
    if tens or all(abs(X[u]-X[v])<=1 for u,v,ell2,c in E):
        if all(ell2==1 for u,v,ell2,c in E):
            assert gamma<=4/(L*L)
    assert C["error"]<=Q(13,2)*C["diameter2"]*gamma
    if C["best"] is not None:
        H=C["patches"][C["best"]]
        assert H["energy"]==sum(c*norm(sub(H["potential"][u],H["potential"][v]),d)
                                for u,v,c in H["edges"])
    for k,H in C["patches"].items():
        assert all(weights[u].get(k) and weights[v].get(k) for u,v,c in H["edges"])
        assert all(H["potential"][u]==p for u,p in H["pins"].items())
    return C

cases=[]
for n in (6,24,60,96):
    for L in (Q(2),Q(5),Q(12),Q(24)):
        cases.append((ring(n,Q(5,4)),L,False))
for L in (Q(1),Q(3,2),Q(2),Q(7,2),Q(10)):
    cases.append((product(Q(5,4)),L,True))
for n in (2,3,4):
    for L in (Q(1),Q(2),Q(7,2)):
        cases.append((tree(n,Q(6,5)),L,False))
for seed in range(12):
    cases.append((arbitrary(seed,Q(7,6)),Q(2+seed%4),False))
strict=multi=0
for data,L,tens in cases:
    C=audit(*data,L,tens)
    strict+=C["max_ratio"]>1
    multi+=C["max_ratio"]>1 and len(C["patches"])>1
assert multi>=6
# A weak fixed conductance can miss an actual obstruction; no inverse claim.
e,_=solve(range(4),[(0,1,1),(0,2,1),(0,3,1)],
          {1:(Q(-6,5),),2:(Q(6,5),),3:(0,)},(1,))
assert e/3==Q(24,25) and Q(6,5)>1  # left/right pair forces radius >=6/5
# Removing the diameter factor is false: growing straight paths have no
# patch with both pins, and gamma -> 0 while their true cap stays 6/5.
for n in (24,60,120):
    l=Q(6,5); Y={i:(l*i,) for i in range(n+1)}
    C=harvest([(i,i+1,1,1) for i in range(n)],{0:Y[0],n:Y[n]},(1,),
              bands({i:i for i in Y},Q(n,3)),Y,l*l)
    assert C["max_ratio"]==0 and C["max_gradient2"]<=Q(36,n*n)
# Unsupported patch cannot be counted as if the endpoints shared a window.
C=harvest([(0,1,1,1)],{0:(0,),1:(2,)},(1,),{0:{0:1},1:{1:1}},
          {0:(0,),1:(2,)},4)
assert C["max_ratio"]==0 and C["partition_energy"]==2
print("%d exact equilibrium graph/cover audits, %d strict energy witnesses, %d with multiple patches; 5 boundary controls."%(len(cases),strict,multi))
