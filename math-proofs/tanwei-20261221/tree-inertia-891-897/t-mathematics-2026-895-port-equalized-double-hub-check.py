"""Cold replay #895 / A418. Same-directory A417 only for cross-check."""
from fractions import Fraction as F
from random import Random
from math import sqrt
from pathlib import Path
from runpy import run_path
from itertools import combinations

D=Path(__file__)
T=run_path(str(D.with_name("t-tool-2026-port-equalized-double-hub.py")))
K=run_path(str(D.with_name("t-tool-2026-kron-cato-fork-envelope.py")))

def full_trace(arms,sets,edges,dist):
    N=len(arms);L=[];v=list(edges)
    for i,(p,s) in enumerate(zip(arms,sets)):
        for x,w in zip(p,s):
            j=N+len(L);L.append((i,x));v.append((i,j,w))
    keep=list(range(N,N+len(L)));C=[[F(0) for j in v2] for v2 in [range(N+len(L))]*(N+len(L))]
    for i,j in combinations(range(len(L)),2):
        u,x=L[i];v2,y=L[j]
        C[N+i][N+j]=C[N+j][N+i]=(x+y+dist[u][v2])**2
    return K['trace'](N+len(L),v,keep,C)

def equality_tests():
    rng=Random(895);counts=[0,0];strict=0
    for z in range(105):
        hubs=3 if z%2 else 2
        edges=[(0,1,F(rng.randint(1,10),5))]
        lengths=[F(rng.randint(1,10),3)];dist=[[F(0)]*hubs for _ in range(hubs)]
        if hubs==3:
            edges+=[(0,2,F(rng.randint(1,7),5)),(1,2,F(rng.randint(1,7),5))]
            lengths += [F(rng.randint(1,9),4),F(rng.randint(1,9),4)]
        for (i,j,g),L in zip(edges,lengths):dist[i][j]=dist[j][i]=L
        for i in range(hubs):
          for j in range(hubs):
           for k in range(hubs):
            dist[j][k]=min(dist[j][k],dist[j][i]+dist[i][k])
        budget=sum(g*L*L for (i,j,g),L in zip(edges,lengths))
        arms=[[F(rng.randint(1,16),rng.randint(1,8)) for i in range(rng.randint(1,5))] for _ in range(hubs)]
        w=[[F(rng.randint(1,12),7) for j in a] for a in arms]
        totals=list(map(sum,w))
        ghost=K['kron'](2*hubs,edges+[(i,hubs+i,s) for i,s in enumerate(totals)],range(hubs,2*hubs))
        ports=[(u-hubs,v-hubs,s,dist[u-hubs][v-hubs]) for u,v,s in ghost]
        q=F(rng.randint(4,12),4)
        A,B,C,D2,M,gap=T['port_equalize'](arms,w,ports,budget,q)
        assert A==full_trace(arms,w,edges,dist)
        eq=[[x]*len(p) for x,p in zip(M,arms)]
        W=[[t/len(p)]*len(p) for t,p in zip(totals,arms)]
        assert C==full_trace(eq,W,edges,dist)
        strict+=gap>0 and q>1
        counts[hubs-2]+=1
        if hubs==2 and min(map(len,arms))>=2:
            _,cap=T['topology_bracket'](*map(len,arms),steps=33)
            assert A<=cap*B
    assert strict>70
    print("exact equalization/Kron checks for two and cyclic three hubs",counts,"strict",strict)

def tau(g,L,A,B,a,b):
    w=[[A/len(a)]*len(a),[B/len(b)]*len(b)]
    x,y,*_=T['port_equalize']([a,b],w,T['two_hub_ports'](A,B,g,L),g*L*L,F(1))
    return float(x/y)

def topology_checks():
    for m,n in ((2,2),(2,3),(3,6),(9,2),(5,5),(40,66),(1000,2000)):
        q,aa,bb,L=T['profile'](m,n);r=sqrt(q)
        U,V=2-2/m,2-2/n
        assert abs(aa+bb+L-1)<1.e-13
        assert abs(aa*sqrt(q-U)+bb*sqrt(q-V)+L*r-sqrt(1-U*aa*aa-V*bb*bb))<1.e-12
        ac,bc,lc=[F(x).limit_denominator(10**9) for x in (aa,bb,L)]
        qlo,qhi=T['fork_square_bracket'](m,ac,n,bc,lc)
        assert abs(float(qhi)-q)<1.e-12
        A=F(L*r/(aa*sqrt(q-U))).limit_denominator(10**8)
        B=F(L*r/(bb*sqrt(q-V))).limit_denominator(10**8)
        assert abs(tau(F(1),lc,A,B,[ac]*m,[bc]*n)-q)<3.e-12
        # Preserve the group's unweighted mean while breaking actual topology symmetry.
        z=[]
        for eps in (F(1,2000),F(1,4000),F(1,8000)):
            arm=[ac+eps,ac-eps]+[ac]*(m-2)
            gap=q-tau(F(1),lc,A,B,arm,[bc]*n)
            z.append(gap/float(eps*eps))
        assert min(z)>0 and max(z)/min(z)<1.04
    assert abs(T['profile'](2,2)[0]-(5+4*sqrt(2))/7)<1.e-13
    qlo,qhi=T['fork_square_bracket'](7,10,3,1,F(1,4))
    assert qlo==qhi==F(4,3)
    print("7 asymmetric/symmetric optimum profiles plus quadratic stress losses")

def main():
    equality_tests();topology_checks()

if __name__=="__main__":main()
