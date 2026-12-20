"""Author replay #564/A87. Install beside A83 pair_refresh_socp.py."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from contextlib import redirect_stdout
import io
import json
import sys
from pair_refresh_socp import realize, check
from reflection_refresh import repair, to_unrestricted, compile_reversible, symmetric_data, _cli


def original(D):
    p2=[[sum(r) for r in A] for A in D];p=list(map(sum,p2))
    @lru_cache(None)
    def pword(w):
        if len(w)==1:return p[w[0]]
        if len(w)==2:return p2[w[0]][w[1]]
        j,a,b=w[-3:]
        return pword(w[:-1])*D[j][a][b]/p2[j][a]
    return pword


def hmm(R):
    P,pi,E=R["P"],R["pi"],R["labels"]
    n=len(pi)
    groups={a:[i for i in range(n) if E[i]==a] for a in set(E)}
    @lru_cache(None)
    def walk(w):
        if len(w)==1:return [pi[i] for i in groups[w[0]]]
        return [sum(x*P[i][j] for x,i in zip(walk(w[:-1]),groups[w[-2]]))
                for j in groups[w[-1]]]
    return lambda w:sum(walk(w))


def replay(D,t,R,L,rev):
    P,pi=R["P"],R["pi"];n=len(pi)
    assert all(pi) and sum(pi)==1
    assert all(sum(row)==1 for row in P)
    assert all(P[i][j]>=t*pi[j] for i,j in product(range(n),repeat=2))
    assert [sum(pi[i]*P[i][j] for i in range(n)) for j in range(n)]==pi
    if rev:
        assert all(pi[i]*P[i][j]==pi[j]*P[j][i] for i,j in product(range(n),repeat=2))
    q,p=hmm(R),original(D);res=0
    for k in range(1,L+1):
        for w in product(range(len(D)),repeat=k):
            assert q(w)==p(w)
            res+=1
    return res


def spike(L):
    m=len(L);mu=F(1,m)
    d=[[mu-v for v in row] for row in L];s=list(map(sum,d))
    return [[[mu*(mu*mu+(s[a]*d[a][j] if j==b else 0)-d[a][j]*d[a][b])
              for b in range(m)] for a in range(m)] for j in range(m)]


def triple():
    mu=F(1,3);D=spike([[F(7,30)]*3 for _ in range(3)]);t=F(9,25)
    X=[[F(1,5),F(1,3),F(3,8)],
       [F(1,4),F(3,8),F(1,5)],
       [F(1,3),F(1,5),F(1,4)]]
    u=[[x*mu for x in row] for row in X]
    assert check(D,t,u)
    R=repair(D,t,u);L=R["L"]
    assert L[0][1]!=L[1][0]
    u2=to_unrestricted(D,t,L)
    assert u2!=u and check(D,t,u2)
    A=compile_reversible(D,t,L)
    return replay(D,t,realize(D,t,u),6,False)+replay(D,t,A,6,True)


def four():
    m=4; t=F(1,4)
    ratio=[F(1,2),F(2,3),F(1,2),F(3,8)]
    L=[[ratio[(b-a)%m]/4 for b in range(m)] for a in range(m)]
    D=spike(L)
    u=to_unrestricted(D,t,L);assert repair(D,t,u)["L"]==L
    G=repair(D,t,u)["shifted"]
    terms=[[(G[a][j][j],[int(j==b) for b in range(m)]) for j in range(m)]
           for a in range(m)]
    A=compile_reversible(D,t,L,terms)
    assert len(A["pi"])==16
    return replay(D,t,A,4,True)


def c5():
    m=5;t=F(16,25);p=F(1,5)
    S=[[F(1) if j==b else F(3,5) if (j-b)%5 in (1,4) else F(0)
        for b in range(m)] for j in range(m)]
    D=[[[p*(p*p+(S[j][b]-F(11,25))/275) for b in range(m)]
        for _ in range(m)] for j in range(m)]
    L=repair(D,t,[[F(4,125)]*m for _ in range(m)])
    assert L["L"]==[[F(4,25)]*m for _ in range(m)]
    G=L["shifted"][0]
    H=[[F(-1) if (j-b)%5 in (1,4) else F(1) for b in range(m)]
       for j in range(m)]
    assert sum(G[j][b]*H[j][b] for j,b in product(range(m),repeat=2))==-F(1,275)


def boundaries():
    D=[[[F(1,2)*(F(1,4)+(-F(1,20) if j==b else F(1,20)))
          for b in range(2)] for a in range(2)] for j in range(2)]
    L=[[F(1,4)]*2 for _ in range(2)];t=F(1,5)
    u=to_unrestricted(D,t,L);r=repair(D,t,u)
    assert any(i==j for a,i,j,z in symmetric_data(D)["c"])
    G=r["shifted"][0];assert G[0][0]*G[1][1]<G[0][1]**2
    try:compile_reversible(D,t,r["L"])
    except ValueError:pass
    else:raise AssertionError("indefinite moment input was compiled")
    DD=[[[F(1,8)]*2 for _ in range(2)] for _ in range(2)]
    o=repair(DD,0,[[0]*2 for _ in range(2)])
    assert o["L"]==[[0,0],[0,0]]
    # Zero slack at a memoryless label: directly compile one state per label.
    R=compile_reversible(DD,F(9,10),[[F(1,2)]*2 for _ in range(2)])
    assert len(R["pi"])==2 and replay(DD,F(9,10),R,4,True)==30
    prev=sys.stdin
    try:
        obj={"D":DD,"t":"9/10","L":[["1/2"]*2 for _ in range(2)],"compile":True}
        sys.stdin=io.StringIO(json.dumps(obj,default=str));s=io.StringIO()
        with redirect_stdout(s):_cli()
        assert json.loads(s.getvalue())["model"]["pi"]==["1/2","1/2"]
    finally:sys.stdin=prev


if __name__=="__main__":
    a,b=triple(),four();c5();boundaries()
    print("PASSED #564/A87: full-prefix equalities",a,b,30,"total",a+b+30)
