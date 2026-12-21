"""A427 author cold replay; Python standard library."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from random import Random
from runpy import run_path

A = run_path(str(Path(__file__).with_name("t-tool-2026-tree-transport-dipoles.py")))
dipoles, gate, km, power, cert = (A[k] for k in (
    "tree_dipoles", "pair_gate", "kernel_matrix", "power_box", "power_certificate"))


def all_physical_paths(edges):
    adj=defaultdict(dict)
    for u,v,w in edges:
        adj[u][v] = adj[v][u] = F(w)
    out={}
    for s in adj:
        todo=[(s,(),F(0))]
        while todo:
            v,path,d=todo.pop()
            out[s,v]=(path,d)
            todo += [(x,path+((v,x),),d+w)
                     for x,w in adj[v].items() if not path or x!=path[-1][0]]
    return out


def dense_box(D,z,p):
    lo=hi=F(0)
    for a,b in combinations(z,2):
        l,u=power(D[a,b],p,52)
        c=2*z[a]*z[b]
        lo+=min(c*l,c*u)
        hi+=max(c*l,c*u)
    return lo,hi


def verify(edges,z,root):
    W,D=dipoles(edges,z,root)
    true=all_physical_paths(edges)
    assert all(x==true[a,b][1] for (a,b),x in D.items())
    assert len(W)<=len(z)-1
    byedge=defaultdict(F)
    bymark=defaultdict(F)
    comp={v:{v} for v in z}
    for a,b,w in W:
        assert z[a]>0>z[b] and w>0 and b not in comp[a]
        bymark[a]+=w
        bymark[b]-=w
        merged=comp[a]|comp[b]
        for v in merged:
            comp[v]=merged
        for e in true[a,b][0]:
            byedge[e]+=w
    assert dict(bymark)==z
    for u,v,_ in edges:
        assert min(byedge[u,v],byedge[v,u])==0
        sidesum=sum(z[k] for k in z if (u,v) in true[k,v][0])
        assert byedge[u,v]-byedge[v,u]==sidesum
    def t(x):
        return 2*x+x*x-x*x*x/F(1000)
    assert 2*max(D.values()) < F(1000,3)
    K=km(D,W,t)
    Q=2*sum(W[i][2]*W[j][2]*K[i][j] for i,j in product(range(len(W)),repeat=2))
    assert Q==sum(z[a]*z[b]*t(D[a,b]) for a,b in product(z,repeat=2))
    counts=[0,0,0]
    for i,j in combinations(range(len(W)),2):
        a,b,_=W[i]
        c,d,_=W[j]
        g,h,A,B,C,E=gate(D,W[i],W[j])
        tg=set(true[a,b][0])
        th=set(true[c,d][0])
        edgemap={(u,v):F(w) for u,v,w in edges}
        assert h==sum((edgemap[e] if e in edgemap else edgemap[e[::-1]])
                      for e in tg&th)
        counts[0 if h else (1 if g else 2)]+=1
        assert A+B+h==D[a,b] and C+E+h==D[c,d]
        assert min(g,h,A,B,C,E)>=0
        assert 2*K[i][j] <= t(D[a,b]+D[c,d])-t(D[a,b])-t(D[c,d])
    return counts


def star_control():
    E=[(0,i,1) for i in range(1,4)]
    z={0:-3,1:1,2:1,3:1}
    assert cert(E,z,F(3,2))["direct"][1]<0
    assert cert(E,z,F(3,2))["row_cap"]<1
    assert cert(E,z,F(8,5))["direct"][0]>0
    leaf=[(0,i,1) for i in range(1,4)]+[(0,7,F(1,1000))]
    assert cert(leaf,{7:-3,1:1,2:1,3:1},F(8,5))["direct"][0]>0
    mixed=[(0,4,1),(1,4,4),(4,5,1),(2,5,3),(3,5,2)]
    Z={0:1,1:-3,2:4,3:-2}
    c=cert(mixed,Z,F(8,5))
    assert c["direct"][1]<0 and c["row_cap"]<1 and len(c["paths"])==3
    c=cert(mixed,Z,F(7,4),scaling=[F(3,2),1,2])
    assert c["direct"][1]<0 and c["row_cap"]<1
    E=[(0,1,1),(1,2,1),(2,3,1)]
    D={k:t[1] for k,t in all_physical_paths(E).items()}
    bad=[(0,3,1),(2,1,1)]
    p=F(3,2)
    B=2*power(F(2),p)[0]-2
    C=power(F(4),p)[1]-power(F(3),p)[0]-1
    assert B>C
    try:
        gate(D,*bad)
        raise AssertionError("reversed overlap was not rejected")
    except ValueError:
        pass
    goods,_=dipoles(E,{0:1,1:-1,2:1,3:-1})
    assert {(a,b) for a,b,_ in goods}=={(0,1),(2,3)}
    assert 4*(power(F(2),F(3,2))[0]-2)>0


def geometry_controls():
    # All three support edges A->B, C->B, C->D on a physical 8-unit spine.
    # Test placements on both sides of, at, and across the midpoint.
    strict_outer=other=0
    for x,y,a,d in product(range(9),range(9),range(1,6),range(1,6)):
        T=sorted({0,8,x,8-y})
        E=[(l,r,r-l) for l,r in zip(T,T[1:])]+[(x,9,a),(8-y,10,d)]
        F0={k:t[1] for k,t in all_physical_paths(E).items()}
        W=[(9,0,1),(8,0,1),(8,10,1)]
        for i,j in combinations(range(3),2):
            gate(F0,W[i],W[j])
        K=km(F0,W,lambda q: q*q)
        if K[0][1]>0 and K[1][2]>0:
            assert K[0][2]<0
            strict_outer+=1
        else:
            other+=1
    assert strict_outer and other
    return strict_outer,other


def main():
    R=Random(904427)
    totals=[0,0,0]
    replays=powers=mixed_count=0
    for j in range(150):
        m=R.randrange(4,13)
        E=[(i,R.randrange(i),F(R.randrange(1,13),R.randrange(1,7)))
           for i in range(1,m+R.randrange(1,7))]
        marks=R.sample(range(len(E)+1), m)
        z={i:R.choice([-5,-4,-3,-2,-1,1,2,3,4,5]) for i in marks[:-1]}
        if sum(z.values()):
            z[marks[-1]]=-sum(z.values())
        assert sum(z.values())==0
        for root in (0,marks[-1]):
            totals=[a+b for a,b in zip(totals,verify(E,z,root))]
            replays+=1
        W,D=dipoles(E,z)
        # p=1 gives an exact cut sign. Others compare independent summations.
        for p in (F(1),F(5,4),F(4,3),F(3,2),F(7,4),F(2)):
            out=cert(E,z,p)
            a,b=out["direct"]
            c,d=dense_box(D,z,p)
            assert max(a,c)<=min(b,d)
            if p in (1,2):
                assert a==b==c==d
            k=len(z)-1
            if p==1 or F(k-1)*(power(F(2),p)[1]/2-1)<1:
                assert b<0
            if len(z)==4 and sum(w>0 for w in z.values())==2 and p==F(7,4):
                assert b<0
                mixed_count+=1
            powers+=1
    star_control()
    outer,other=geometry_controls()
    assert mixed_count and all(totals)
    print("root replays:",replays,"positive-power enclosures:",powers,
          "mixed-sign 4-mark random certificates at p=7/4:",mixed_count)
    print("coherent quartet kinds (overlap, positive bridge, endpoint):",totals)
    print("transport three-edge support cases at p=2:",outer,other)
    print("equal-star, leaf-only near-star, hidden genuine tree, opposite overlap, and four-cycle controls passed")


if __name__=="__main__":
    main()
