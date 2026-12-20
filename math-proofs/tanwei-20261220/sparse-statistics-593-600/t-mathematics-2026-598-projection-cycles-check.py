"""Author replay for #598/A121; companion projection_cycles.py."""
from collections import Counter,defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import combinations,product
from math import log
from random import Random

from projection_cycles import (balanced, dot, failure_interval, fibre_cycles,
                               grid_bits, joint_compress, log_bounds,
                               one_sided_vertices, pinning_determinants,recommend)


def _dec(fr):
    return Decimal(fr.numerator)/Decimal(fr.denominator)


def budgets():
    rng=Random(598)
    checks=0
    with localcontext() as ctx:
        ctx.prec=120
        for n in list(range(1,60))+[rng.randrange(10**18,10**28) for _ in range(40)]:
            lo,hi=log_bounds(n)
            target=Decimal(n).ln()
            assert _dec(lo)-Decimal("1e-110")<=target<=_dec(hi)+Decimal("1e-110")
            checks+=1
        for d in range(2,9):
            for B in (4,9,71,1401,10000019):
                m=rng.randrange(d,d+90)
                blocks=balanced(d,m)
                lo,hi=failure_interval(B,blocks)
                l=Decimal(B).ln()
                x=l/Decimal(2).ln()
                f=[x]
                for j in range(max(blocks)):
                    x*=1-Decimal(m)/(4*(m-j)*l)
                    f.append(x)
                exact=sum(f[t] for t in blocks)
                assert _dec(lo)<=exact<=_dec(hi)
                checks+=1
    report={}
    for d in (2,3,8):
        for q in (100,1000,10000,10**6):
            for other in (None,q):
                hint=recommend(d,q,other=other)
                if hint["method"]=="cycle contraction":
                    assert hint["interval"][1]<1
                    B=hint["vertices"]
                    s=d*(B-1)
                    ub=1+max(d.bit_length(),(B*s).bit_length()+s*(hint["m"]*B*B).bit_length())
                    assert grid_bits(d,hint["m"],B,7)==ub+7
                report[d,q,other]=hint["m"]
    assert report[2,1000,1000]==133 and report[2,1000,None]==255
    assert report[3,10000,10000]==363 and report[3,10000,None]==647
    return checks,len(report)


def products():
    cases=0
    odd=0
    for d in range(2,6):
        words=list(product(range(3),repeat=d))
        ds=tuple(tuple(int(i==j) for i in range(d)) for j in range(d))
        coeff=(1,-2,1)
        signs={}
        for x in words:
            val=1
            for z in x:
                val*=coeff[z]
            signs[x]=val
        assert sum(signs.values())==0
        assert sum(v>0 for v in signs.values())!=sum(v<0 for v in signs.values())
        for a in ds:
            counts=defaultdict(int)
            for v,w in signs.items():
                counts[dot(a,v)]+=w
            assert not any(counts.values())
        edges=fibre_cycles(words,ds)
        assert all(dot(ds[j],words[u])==dot(ds[j],words[v]) for u,v,j in edges)
        degrees=Counter((j,x) for u,v,j in edges for x in (u,v))
        assert len(degrees)==d*len(words) and set(degrees.values())=={2}
        # Now use only one coordinate: three distinct words on the same
        # level yield an odd fibre, with no perfect matching.
        triple=tuple((i,0) for i in range(3))
        assert len(fibre_cycles(triple,((0,1),)))==3
        odd+=1
        cases+=len(edges)
    return cases,odd


def cuts():
    rng=Random(2611)
    checked=0
    for _ in range(45):
        b=rng.randrange(4,10)
        m=rng.randrange(3,12)
        G=[]
        for color in range(m):
            v=list(range(b))
            rng.shuffle(v)
            i=0
            while i<b:
                tail=b-i
                z=tail if tail<4 else rng.choice(list(range(2,tail-1)))
                c=v[i:i+z]
                G.extend((c[j],c[(j+1)%z],color) for j in range(z))
                i+=z
        def density(S):
            return sum(u in S and v in S for u,v,h in G)/(len(S)*log(len(S)))
        W=max((set(S) for r in range(2,b+1) for S in combinations(range(b),r)),
              key=density)
        rho=density(W)
        w=len(W)
        assert rho+1e-10>=m/log(b)
        for h in range(1,w//2+1):
            for S in combinations(W,h):
                X=set(S)
                cross={j for u,v,j in G if u in W and v in W and (u in X)!=(v in X)}
                assert len(cross)+1e-10>=rho/2*log(2*w/h)
                checked+=1
    return checked


def compression():
    cases=0
    for d,q in ((2,2),(2,3),(2,4),(2,6),(3,2),(3,3),(4,2)):
        ds=tuple(tuple(int(i==j) for i in range(d)) for j in range(d))
        p={v:F(1,q**d) for v in product(range(q),repeat=d)}
        fixed={(i,)*d:F(1,q) for i in range(q)}
        out=joint_compress(p,fixed,ds)
        assert len(out)<=d*(q-1)+1
        assert len(out)<len(p) and out!=fixed
        for a in ds:
            pp,pout,pfix=(defaultdict(F) for _ in range(3))
            for law,m in ((p,pp),(out,pout),(fixed,pfix)):
                for v,w in law.items():
                    m[dot(a,v)]+=w
            assert pp==pout==pfix
        cases+=1
    return cases


def pins():
    V=(0,1,2,3)
    trees=(((0,1,0),(1,2,1),(2,3,0)),((0,2,2),(0,3,3),(1,3,2)))
    d,w=pinning_determinants(V,trees,((1,0),(0,1),(1,1),(1,3)))
    assert d and abs(w)==1
    d,w=pinning_determinants(V,trees,((1,0),(1,0),(1,0),(1,0)))
    assert d==0 and abs(w)==1
    bad=(((0,1,0),(1,2,1),(2,3,0)),((0,2,2),(0,3,0),(1,3,2)))
    try:
        pinning_determinants(V,bad,((1,0),(0,1),(1,1),(1,3)))
        raise AssertionError("shared colours were not rejected")
    except ValueError as exc:
        assert "shared" in str(exc)
    try:
        fibre_cycles(((0,0),(2,0)),((1,0),))
        raise AssertionError("singleton unexpectedly passed")
    except ValueError as exc:
        assert "singleton" in str(exc)
    return 4


if __name__=="__main__":
    a=budgets()
    b=products()
    c=cuts()
    d=compression()
    e=pins()
    print("A121 PASS: rational bounds=%d, direction counts=%d, cycle edges=%d,"
          " odd controls=%d, densest-set cuts=%d, sparse completions=%d,"
          " pinning/singleton controls=%d" % (a+b+(c,d,e)))
