"""Author replay of #560. Save A83 as pair_refresh_socp.py beside this file."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import io
import json
import sys
from contextlib import redirect_stdout
from pair_refresh_socp import check, cone_data, realize, _cli


def pair_and_word(D):
    m=len(D)
    B=[[sum(row) for row in s] for s in D]
    p=list(map(sum,B))

    @lru_cache(None)
    def oracle(w):
        if not w: return F(1)
        if len(w)==1: return p[w[0]]
        if len(w)==2: return B[w[0]][w[1]]
        a,b,c=w[-3:]
        return oracle(w[:-1])*D[a][b][c]/B[a][b]
    return oracle


def residual_word(p,t):
    @lru_cache(None)
    def raw(w):
        return p(w)-t*sum(raw(w[:j])*p(w[j:]) for j in range(1,len(w)))
    return lambda w: raw(w)/(1-t)**(len(w)-1) if w else F(1)


def actual(R,key):
    labels=R["labels"]
    groups={c:tuple(i for i,a in enumerate(labels) if a==c) for c in set(labels)}
    P=R[key];pi=R["pi"]

    @lru_cache(None)
    def advance(w):
        if len(w)==1: return tuple(pi[j] for j in groups[w[0]])
        return tuple(sum(x*P[i][j] for x,i in zip(advance(w[:-1]),groups[w[-2]]))
                     for j in groups[w[-1]])
    return lambda w:sum(advance(w)) if w else F(1)


def replay(D,t,u,depth,expected):
    assert check(D,t,u)
    R=realize(D,t,u)
    n=len(R["pi"]);pi=R["pi"]
    assert len(R["labels"])==expected==n and all(pi) and sum(pi)==1
    for key in ["Q","P"]:
        P=R[key]
        assert all(sum(row)==1 and all(v>=0 for v in row) for row in P)
        assert [sum(pi[i]*P[i][j] for i in range(n)) for j in range(n)]==pi
    assert min(R["P"][i][j]/pi[j] for i,j in product(range(n),repeat=2))>=t
    p=pair_and_word(D)
    q=residual_word(p,t)
    count=0
    for model,oracle in [(actual(R,"P"),p),(actual(R,"Q"),q)]:
        for k in range(1,depth+1):
            for w in product(range(len(D)),repeat=k):
                assert model(w)==oracle(w), (t,k,w,model(w),oracle(w))
                count+=1
    return R,count


def c5():
    m=5; a=F(1,5)
    S=[[F(1) if j==b else F(3,5) if (j-b)%5 in (1,4) else F(0)
        for b in range(m)] for j in range(m)]
    D=[[[a*(a*a+(S[j][b]-F(11,25))/275) for b in range(m)]
        for _ in range(m)] for j in range(m)]
    t=F(16,25)
    u=[[F(4,125)]*m for _ in range(m)]
    C=cone_data(D)
    for a in range(m):
        j,b=(a-1)%5,(a+1)%5
        assert C["K"][j][a][b]==F(24,125) and C["d"][j][a][b]==-F(1,125)
        assert (j,a,b,F(1,625)) in C["negative"]
    for tau in [t,F(641,1000),F(17,25),F(19,20)]:
        M=F(24,125)-tau/5
        assert (max(0,M)**2/4==tau/625) == (tau==t)
        if tau>t: assert max(0,M)**2/4<tau/625
    R,count=replay(D,t,u,4,25)
    pi,P=R["pi"],R["P"]
    assert any(pi[i]*P[i][j]!=pi[j]*P[j][i] for i,j in product(range(25),repeat=2))
    assert min(P[i][j]/pi[j] for i,j in product(range(25),repeat=2))==t
    try: check(D,F(641,1000),u)
    except ValueError: pass
    else: raise AssertionError("overcritical proposed certificate accepted")
    return count


def asymmetric():
    m=3;t=F(1,2)
    C=[[F(0),F(1,2),F(1,2)],[F(2,3),F(1,6),F(1,6)],[F(1,3)]*3]
    mu=[[F(1,6)+v/2 for v in r] for r in C]
    d=[[F(0)]*3,[F(0),F(1,100),-F(1,100)],[F(0),-F(3,200),F(3,200)]]
    D=[[[mu[j][a]*(mu[a][b]+(d[j][b] if a==0 else 0))/3 for b in range(m)]
        for a in range(m)] for j in range(m)]
    u=[[F(0)]*3,[F(1,20),F(0),F(0)],[F(1,20),F(0),F(0)]]
    R,count=replay(D,t,u,6,4)
    assert R["states"]==[(1,0),(2,0),(-1,1),(-1,2)]
    assert actual(R,"Q")((0,0))==0
    assert actual(R,"P")((0,1))!=actual(R,"P")((1,0))
    R0,count0=replay(D,0,[[0]*3 for _ in range(3)],4,9)
    assert R0["P"]==R0["Q"]
    # Asymmetric case: q[00]=0 makes a direct word obstruction at larger t.
    assert residual_word(pair_and_word(D),t+F(1,100))((0,0))<0
    return count,count0


def iid_cli():
    D=[[[F(1,8)]*2 for _ in range(2)] for _ in range(2)]
    u=[[0]*2 for _ in range(2)]
    R,count=replay(D,F(999,1000),u,5,2)
    assert R["P"]==R["Q"]==[[F(1,2)]*2 for _ in range(2)]
    obj={"D":D,"t":"999/1000","u":u}
    prev=sys.stdin
    try:
        sys.stdin=io.StringIO(json.dumps(obj,default=str));out=io.StringIO()
        with redirect_stdout(out): _cli()
        assert json.loads(out.getvalue())["pi"]==["1/2","1/2"]
    finally: sys.stdin=prev
    return count


if __name__=="__main__":
    counts=[c5(),*asymmetric(),iid_cli()]
    print(f"PASSED #560 / A83 exact complete author replay: {counts}, total {sum(counts)} word equalities.")
