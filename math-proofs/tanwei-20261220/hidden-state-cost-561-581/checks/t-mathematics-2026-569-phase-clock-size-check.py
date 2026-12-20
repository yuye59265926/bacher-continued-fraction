"""Author replay #569/A92. Optional model tests use A91 refresh_disk."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from contextlib import redirect_stdout
import io
import json
import sys
from phase_clock import sector_excludes, regular_upper, compile_small, _cli
from refresh_disk import clock, regenerate, _mv


def sector_oracle(n,c,s,eta,Q):
    r=1-eta
    x,y=F(1),F(0)
    for q in range(1,Q+1):
        x,y=r*(c*x-s*y),r*(s*x+c*y)
        # Same inequality checked by integer-cleared sectors in the tool.
        if 3*abs(y)>n*(1-x):
            return q, x, y
    return None


def verify_sectors():
    tests=0
    for (c,s),e,n in product([(F(3,5),F(4,5)),(F(5,13),F(12,13)),
                               (F(21,29),F(-20,29))],
                              [F(1,20),F(1,100),F(1,1000)],range(3,20)):
        p=sector_oracle(n,c,s,e,4*n)
        out=sector_excludes(n,c,s,e)
        assert bool(out)==bool(p)
        if p:
            assert (out["power"],out["re"],out["im"])==p
            assert out["margin"]>0
        tests+=1
    return tests


def oracle(T):
    @lru_cache(None)
    def row(w):
        if not w:return F(1),F(0),F(0)
        return _mv(T[w[-1]],row(w[:-1]))
    return lambda w:row(w)[0]


def actual(R):
    P,p,L=R["P"],R["pi"],R["labels"]
    group=[[i for i,z in enumerate(L) if z==a] for a in range(3)]
    @lru_cache(None)
    def step(w):
        if len(w)==1:return [p[i] for i in group[w[0]]]
        return [sum(x*P[i][j] for i,x in zip(group[w[-2]],step(w[:-1])))
                for j in group[w[-1]]]
    return lambda w:sum(step(w))


def models():
    counts=[]; c,s=F(3,5),F(4,5)
    for eta,m,L in [(F(1,20),12,6),(F(1,100),20,6),(F(1,1000),34,4)]:
        out=compile_small(c,s,eta,m)
        P,p=out["P"],out["pi"];n=len(p)
        assert n==m+2 and sum(p)==1
        assert all(sum(r)==1 for r in P)
        assert all(P[i][j]>=out["certified_refresh"]*p[j]>0 for i,j in product(range(n),repeat=2))
        assert [sum(p[i]*P[i][j] for i in range(n)) for j in range(n)]==p
        T=clock();exact=oracle(regenerate(T,eta));real=actual(out)
        count=0
        for k in range(1,L+1):
            for w in product(range(3),repeat=k):
                assert exact(w)==real(w);count+=1
        counts.append((eta,n,count))
    try:compile_small(c,s,F(1,100),4)
    except ValueError:pass
    else:raise AssertionError("invalid tiny polygon accepted")
    return counts


def table_and_cli():
    out=[]
    for eta in [F(1,1000),F(1,10000)]:
        u=regular_upper("3/5","4/5",eta,300)
        assert u["method"]=="phase return" and u["vertices"]%2==0 and u["cool"]==eta/2
        n=u["vertices"];x,y=F(1),F(0)
        for _ in range(n):x,y=(3*x-4*y)/5,(4*x+3*y)/5
        assert 169*((1-x)**2+y*y)<=u["cool"]**2*n**4
        lo=max((k+1 for k in range(3,50) if sector_excludes(k,"3/5","4/5",eta)),default=3)
        out.append((eta,lo,u["states"]))
    prev=sys.stdin
    try:
        sys.stdin=io.StringIO('{"cos":"3/5","sin":"4/5","eta":"1/1000","exclude_n":21}')
        s=io.StringIO()
        with redirect_stdout(s):_cli()
        obj=json.loads(s.getvalue())
        assert obj["lower_witness"]["kind"]=="sector" and obj["upper"]["states"]==90
    finally:sys.stdin=prev
    return out


if __name__=="__main__":
    sec=verify_sectors();obs=models();tab=table_and_cli()
    print("PASSED #569/A92:",sec,"exact sector comparisons;",sum(r[2] for r in obs),"word checks.")
    print("Explicit positive models:",obs,"; exact dimension brackets:",tab)
