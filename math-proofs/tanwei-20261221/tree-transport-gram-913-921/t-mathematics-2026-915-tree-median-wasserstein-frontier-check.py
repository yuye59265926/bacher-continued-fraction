"""Cold author replay for #915/A438; Python standard library only."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
from collections import defaultdict
from math import lcm
import random

TOOL="t-tool-2026-tree-median-wasserstein-frontier.py"


def graph(edges):
    G=defaultdict(list)
    for a,b,d in edges:
        G[a].append((b,F(d)));G[b].append((a,F(d)))
    return G


def walk(G,x,blocked=-1):
    Q=[(x,blocked,F(0))]
    for v,parent,d in Q:
        Q.extend((w,v,d+c) for w,c in G[v] if w!=parent)
    return {v:d for v,pr,d in Q}


def naive(G,w,x,p):
    for v,s in G[x]:
        B=walk(G,v,x)
        need=sum(w[i] for i in B)-F(1,2)
        if need<=0:continue
        z=F(0)
        for i,d in sorted(B.items(),key=lambda q:q[1]):
            take=min(need,w[i]); need-=take
            z+=take*(s+d)**p
        assert need==0
        return z
    return F(0)


def pair_dp(G,w,x,y,p):
    A,B=walk(G,x),walk(G,y);L=A[y]
    S=2*lcm(*(q.denominator for q in w))
    K=S//2; C={0:F(0)}
    for z,q in enumerate(w):
        mass=int(q*S)
        a=0 if B[z]==A[z]+L else A[z]**p
        b=0 if A[z]==B[z]+L else B[z]**p
        D={}
        for i,val in C.items():
            for c in range(min(K-i,mass)+1):
                u=val+a*c+b*(mass-c)
                if (i+c) not in D or D[i+c]>u:D[i+c]=u
        C=D
    return C[K]/S


def main():
    A=run_path(str(Path(__file__).with_name(TOOL)))
    Tree=A["MedianTree"]
    rng=random.Random(915438)
    vertex=edge=query=pair=0
    for zz in range(72):
        n=2+zz%16
        E=[(j,rng.randrange(j),F(rng.randint(1,14),rng.randint(1,7))) for j in range(1,n)]
        u=[rng.randrange(5) for i in range(n)];u[rng.randrange(n)]+=1
        w=[F(a,sum(u)) for a in u]; p=1+zz%4
        G=graph(E);M=Tree(E,w,p)
        for i in range(n):
            assert M.vertex_cost(i)==naive(G,w,i,p)
            vertex+=1
            if i==M.root:continue
            v=M.parent[i];d=M.edge_profile(i).length
            for t in (d/3,2*d/3):
                Z=graph([(a,b,l) for a,b,l in E if {a,b}!={i,v}]+[(v,n,t),(n,i,d-t)])
                assert M.edge_profile(i).cost(t)==naive(Z,w+[F(0)],n,p)
                edge+=1
            assert M.edge_profile(i).coeff[0]>=M.vertex_cost(v)
        for k in range(5):
            a,b=rng.randrange(n),rng.randrange(n)
            rr=F(rng.randint(0,25),rng.randint(1,7))
            Q=walk(G,a)
            avoid=set(range(n)) if b==M.root else set(walk(G,b,M.parent[b]))
            expect=tuple(sum((w[z]*d**j for z,d in Q.items() if z not in avoid and d<=rr),F(0))
                         for j in range(p+1))
            assert M.outside_prefix(a,b,rr)==expect
            query+=1
        for q in range(2):
            a,b=rng.sample(range(n),2)
            D=M.segment_cost(a,b)
            assert D["cost"]==pair_dp(G,w,a,b,p)
            V=[F(0)]*n; c=F(0); src=[F(0)]*n
            for i,j,q in D["moves"]:
                src[i]+=q;V[j]+=q;c+=q*walk(G,i)[j]**p
            assert src==w and c==D["cost"] and naive(G,V,a,p)==naive(G,V,b,p)==0
            pair+=1

    # Unique central median; positive cost jump on entry to EMPTY fourth arm.
    E=[(0,i,1) for i in range(1,5)]
    M=Tree(E,[0,F(1,3),F(1,3),F(1,3),0],2)
    assert [M.vertex_cost(i) for i in range(5)]==[0,F(2,3),F(2,3),F(2,3),F(2)]
    C=M.edge_profile(4)
    assert C.coeff==(F(1,2),F(1),F(1,2))
    assert C.budget(F(49,100))["edge"]=="sealed"
    assert C.budget(F(1,2))["edge"]=="no positive offset"
    K=C.budget(F(9,8))
    assert K["offset"][0]==F(1,2) and K["offset"][1]-K["offset"][0]<=F(1,1<<40)

    # A vertex atom yields a zero jump into one child; side mass yields a true jump.
    E=[(0,1,1),(1,2,1),(1,3,1)]
    M=Tree(E,[F(3,4),F(1,4),0,0],1)
    assert M.edge_profile(2).coeff[0]==M.vertex_cost(1)==F(1,4)
    M=Tree(E,[F(3,4),0,0,F(1,4)],1)
    assert M.vertex_cost(1)==F(1,4) and M.edge_profile(2).coeff[0]==F(1,2)
    # One-distribution median set vs union of candidates (unbounded ratio).
    E=[(0,1,1),(0,2,1),(0,3,9)];p=2
    M=Tree(E,[F(3,4),0,0,F(1,4)],p)
    assert M.vertex_cost(1)==M.vertex_cost(2)==F(1,2)
    assert M.segment_cost(1,2)["cost"]==F(103,4)
    Q=Tree([], [1],1)
    assert Q.vertex_cost(0)==0 and Q.segment_cost(0,0)["cost"]==0

    # More-than-tiny tree; all edge profiles, plus independent scattered checks.
    n=255
    E=[(j,(j-1)//2,1+(j%5)) for j in range(1,n)]
    u=[1+i%7 for i in range(n)];m=[F(a,sum(u)) for a in u]
    M=Tree(E,m,3);G=graph(E)
    profiles=[M.edge_profile(i) for i in range(n) if i!=M.root]
    assert len(profiles)==254
    for i in range(0,n,11):
        assert M.vertex_cost(i)==naive(G,m,i,3)
    print("PASS:",vertex,"exact vertex costs,",edge,"edge interior costs,",query,
          "moment queries,",pair,"joint endpoints, and a 254-profile tree.")


if __name__=="__main__":
    main()
