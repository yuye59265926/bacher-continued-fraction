"""Author cold replay; A449 script must be in the same directory."""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from random import Random
import runpy

NAME="t-tool-2026-treewidth-clock-h0-h1-dp.py"

def brute_profile(n,E,x,T):
    R=[]
    for t in T:
        A={i for i in range(n) if x[i]<=t}
        M={i:set() for i in A};k=0
        for i,(u,v) in enumerate(E,n):
            if u in A and v in A and x[i]<=t:
                k+=1;M[u].add(v);M[v].add(u)
        used=set();c=0
        for u in A:
            if u in used:continue
            c+=1;used.add(u);q=[u]
            for v in q:
                for z in M[v]-used:
                    used.add(z);q.append(z)
        R.append((c,k-len(A)+c))
    return R

def main():
    A=runpy.run_path(str(Path(__file__).with_name(NAME)))
    DP=A['ClockTreeDP']
    # Treewidth exactly two; H0-optimal H1 tradeoff already on this theta.
    n=5;E=[(0,1),(0,3),(2,3),(0,4),(1,4),(2,4)]
    D=DP(n,E,[(0,1,4),(0,3,4),(2,3,4)],[(0,1),(1,2)])
    L=(0,)*11;U=(0,0,0,2,1)+(0,)*6
    z=D.simultaneous(L,U)
    assert not z['possible'] and z['lower_envelope']==(0,1,2) and z['gap']==1
    assert [brute_profile(n,E,x,(0,1,2)) for x in
            [(0,0,0,0,1)+(0,)*6,(0,0,0,2,0)+(0,)*6]]==[
            [(1,0),(1,2),(1,2)],[(1,1),(1,1),(1,2)]]
    # A cycle formed only at a genuine join: two paths a--leaf--b.
    E=[(0,2),(1,2),(0,3),(1,3)]
    J=DP(4,E,[(0,1),(0,1,2),(0,1,3)],[(0,1),(0,2)])
    assert any(k=='join' for k,ch,v,B in J.nodes)
    assert J.optimize((0,)*8,(0,)*8)['profile']==((1,1),)
    try:DP(4,E,[(0,1,2),(0,1),(2,3)],[(0,1),(1,2)])
    except ValueError:pass
    else:raise AssertionError("bad tree decomposition accepted")

    rng=Random(926);cnt=nc=0
    for r in range(75):
        if r%2:
            n=4;B=[(0,1),(0,1,2),(0,1,3)]
            E=[e for e in [(0,1),(0,2),(1,2),(0,3),(1,3)] if rng.randrange(4)]
            D=DP(n,E,B,[(0,1),(0,2)])
        else:
            n=rng.randrange(2,5);E=[e for e in combinations(range(n),2) if rng.randrange(3)]
            D=DP(n,E)
        m=n+len(E)
        L=tuple(rng.randrange(3)-1 for i in range(m))
        U=tuple(a+rng.randrange(2) for a in L)
        T=sorted(set(L+U));w=[F(rng.randrange(5),3) for t in T]
        feas=[]
        for x in product(*([t for t in T if a<=t<=b] for a,b in zip(L,U))):
            P=brute_profile(n,E,x,T)
            feas.append(P);nc+=1
        g=D.optimize(L,U,w)
        e=min((sum(a for a,b in P),sum(q*b for q,(a,b) in zip(w,P))) for P in feas)
        assert g['cost']==e and list(g['profile'])==brute_profile(n,E,g['clocks'],T)
        if r<35:
            q=D.simultaneous(L,U)
            V={tuple(b for a,b in P) for P in feas if sum(a for a,b in P)==e[0]}
            lo=tuple(map(min,zip(*V)))
            assert q['lower_envelope']==lo and q['possible']==(lo in V)
            assert q['gap']==min(map(sum,V))-sum(lo)
        cnt+=1
    print(f"author cold: {cnt} correctness boxes, {nc} independent clock/profile enumerations")
    print("treewidth-2 simultaneous-H1 counter, genuine join cycle and bad decomposition verified")

if __name__=="__main__":main()
