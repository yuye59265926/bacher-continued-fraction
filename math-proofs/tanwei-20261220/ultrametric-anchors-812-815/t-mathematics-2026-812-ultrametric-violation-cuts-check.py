"""Cold replay #812/A335. Brute erasure reference uses strict threshold reachability."""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from random import Random
from runpy import run_path
M=run_path(str(Path(__file__).with_name("t-tool-2026-ultrametric-violation-cuts.py")))
V=M["Verifier"]
key=M["key"]


def metric(u):
    n=len(u)
    return all((u[i][j]==0 if i==j else u[i][j]>0)
               and u[i][j]==u[j][i]
               and all(u[i][j]<=max(u[i][k],u[k][j]) for k in range(n))
               for i in range(n) for j in range(n))

def matrix(n,t):
    u=[[0]*n for _ in range(n)]
    for (i,j),x in zip(combinations(range(n),2),t):
        u[i][j]=u[j][i]=x
    return u

def reaches(edges,s,t):
    seen={s}
    while True:
        old=len(seen)
        for a,b in edges:
            if a in seen or b in seen:
                seen.update((a,b))
        if t in seen:
            return True
        if len(seen)==old:
            return False

def oracle_ok(z,keep,mode,i,j,v):
    if mode=="raise":
        return not reaches([e for e in keep if z.u[e[0]][e[1]]+z.tau<=v],i,j)
    up={e:z.u[e[0]][e[1]]+z.tau for e in keep}
    p=key(i,j)
    up[p]=min(up.get(p,v),v)
    for a,b in keep:
        L=z.u[a][b]-z.tau
        if reaches([e for e,w in up.items() if w<L],a,b):
            return False
    return True

def brute(z,mode,i,j,v):
    E=tuple(z.w)
    ans=sum(z.w.values(),F(0))
    for mask in range(1<<len(E)):
        keep=[e for j0,e in enumerate(E) if mask>>j0&1]
        cost=sum(z.w[e] for e in E if e not in keep)
        if cost>=ans:
            continue
        if oracle_ok(z,keep,mode,i,j,v):
            ans=cost
    return ans

def flow_ok(c,n):
    A={(i,j):v for i,j,v in c.dual.arcs}
    F0=c.dual.net_flow
    S=set(c.dual.side)
    s,t=c.pair
    assert s in S and t not in S
    val=sum(v for (i,j),v in A.items() if i in S and j not in S)
    assert val==c.cost==c.dual.value
    net=[F(0)]*n
    seen=set()
    for i,j,v in F0:
        assert i<j and (i,j) not in seen
        seen.add((i,j))
        assert -A.get((j,i),0)<=v<=A.get((i,j),0)
        net[i]+=v;net[j]-=v
    assert set(A).issubset(seen|{(j,i) for i,j in seen})
    assert net==[val if i==s else -val if i==t else 0 for i in range(n)]

def replay(z):
    raised=down=0
    for i,j in combinations(range(z.n),2):
        h=z.u[i][j]
        for lev in (F(0),h+z.tau,h+z.tau+F(1,3),max(map(max,z.u))+z.tau):
            g=z.raise_cut(i,j,lev)
            assert g.cost==brute(z,"raise",i,j,lev)
            v=z.witness(g)
            assert metric(v) and v[i][j]>lev and z.violation_cost(v)==g.cost
            flow_ok(g,z.n)
            raised+=1
        g=z.down_cut(i,j)
        if h<=z.tau:
            assert g is None
        else:
            for t in ((h-z.tau)/2,(h-z.tau)/17,(h-z.tau)*F(19,20)):
                assert g.cost==brute(z,"down",i,j,t)
                v=z.witness(g,t)
                assert metric(v) and 0<v[i][j]<=t and z.violation_cost(v)==g.cost
                down+=1
            flow_ok(g,z.n)
    return raised,down

def run():
    rng=Random(812)
    n=4
    cand=[matrix(n,x) for x in product((1,2,3),repeat=6)]
    cand=[x for x in cand if metric(x)]
    R=D=G=0
    for u in cand:
        w={(i,j):F(rng.randrange(6),3) for i,j in combinations(range(n),2)}
        for tau in (F(0),F(1,2),F(1),F(2)):
            z=V(u,tau,w)
            a,b=replay(z);R+=a;D+=b
            c,v=z.global_witness(tau+F(1,4))
            assert metric(v) and max(abs(v[i][j]-u[i][j])
                                     for i,j in combinations(range(n),2))>tau+F(1,4)
            want=min(min(brute(z,"raise",i,j,u[i][j]+tau+F(1,4)),
                         brute(z,"down",i,j,(u[i][j]-tau-F(1,4))/2)
                         if u[i][j]>tau+F(1,4) else F(100))
                         for i,j in combinations(range(n),2))
            assert c.cost==want==z.violation_cost(v)
            G+=1
    # A genuinely two-sided directed graph cut: neither terminal-only
    # probing nor treating both full original components is optimal.
    u=[[0 if i==j else 1 if i//3==j//3 else 6 for j in range(6)] for i in range(6)]
    w={(0,1):5,(1,2):1,(3,4):5,(4,5):1,(0,3):1,(1,4):1,(2,3):8,(0,5):8}
    z=V(u,1,w)
    cut=z.down_cut(0,3)
    assert cut.cost==brute(z,"down",0,3,F(1,50))==4
    assert cut.side_a==(0,1) and cut.side_b==(3,4)
    flow_ok(cut,z.n)
    assert z.ranges(0,3,3)[0]==5 and z.ranges(0,3,4)[0]==0
    # Dense star: leaf-pair bins are size 1, yet lower escape impossible,
    # and upward escape first requires a full cut of cost n-1.
    n=5;u=[[int(i!=j) for j in range(n)] for i in range(n)]
    z=V(u,1)
    assert z.global_margin().cost==4
    assert z.ranges(0,1,3)==(0,F(2)) and z.ranges(0,1,4)==(0,None)
    # Closely spaced cherries: min child bin cost 4, true margin only 1.
    u=((0,2,3,3),(2,0,3,3),(3,3,0,2),(3,3,2,0))
    w={(0,1):4,(2,3):4,(0,2):1,(0,3):1,(1,2):1,(1,3):1}
    z=V(u,1,w)
    assert z.global_margin().cost==1
    # When adjacent heights are separated the child-bin formula is exact.
    U=tuple(tuple(3*x for x in row) for row in u)
    z=V(U,1,w)
    assert z.global_margin().cost==4
    print("PASS #812/A335:",len(cand),"4-point ultrametrics;",
          R,"raise cuts;",D,"down cuts;",G,"global witnesses vs brute erasures;",
          "directed, both gap failures, and budget range controls")
if __name__=="__main__":
    run()
