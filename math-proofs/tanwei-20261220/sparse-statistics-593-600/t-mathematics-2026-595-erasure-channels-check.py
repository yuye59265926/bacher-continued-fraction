"""Author replay for #595/A118. Companion erasure_channels.py."""
from fractions import Fraction as F
from itertools import combinations, product
from math import sqrt
from random import Random

from erasure_channels import (binary_channel, binary_extreme_scopes, central_obstruction, isolate_cells,
                              marginal, positive_channel, singular_channel)


def expected(law, rate):
    out = {v:rate*p for v,p in law.items() if rate*p}
    if rate<1:
        out[None]=1-rate
    return out


def check(ch,laws,budget):
    assert min(len(s) for s in ch.scopes)>=0
    assert max(len(s) for s in ch.scopes)<=budget
    assert 0<ch.success<=1
    for law in laws:
        assert ch.apply(law)==expected(law,ch.success)
    for i,s in enumerate(ch.scopes):
        observed={w for law in laws for w in marginal(law,s)}
        for z in observed:
            r=ch.row(i,z)
            assert sum(r.values())==1 and all(p>=0 for p in r.values())


def normalized(rows,offset):
    w=tuple((j+offset+2)**2 for j in range(len(rows)))
    return dict(zip(rows,(F(p,sum(w)) for p in w)))


def primary_pairs():
    n=3
    words=tuple(product((0,1),repeat=n))
    families=[f for k in range(1,4) for f in combinations(words,k)]
    count=exact=0
    for i,a in enumerate(families):
        for j,b in enumerate(families):
            laws=(normalized(a,i%4),normalized(b,j%5))
            q=max(map(len,laws))
            ch=binary_channel(*laws)
            check(ch,laws,q)
            assert len(ch.scopes)<=12 and ch.success>=F(1,12)
            exact += ch.success==1
            count +=1
    return count,exact


def stars(r):
    z=(0,)*(2*r-1)
    u=z[:-1]+(1,)
    a,b={z:F(1,2)},{u:F(1,2)}
    for i in range(r-1):
        k=i+r-1
        b[z[:i]+(1,)+z[i+1:]]=F(1,2*(r-1))
        a[u[:k]+(1,)+u[k+1:]]=F(1,2*(r-1))
    return a,b


def hockey(a,b,t):
    raw=sum(max(0,p-t*b.get(v,0)) for v,p in a.items())
    return raw-max(0,1-t)


def triangle(a,b):
    return sum((a.get(v,0)-b.get(v,0))**2/(a.get(v,0)+b.get(v,0))
               for v in set(a)|set(b))


def structured_pairs():
    rng=Random(20261220)
    noisy=topups=left=0
    for r in (3,4,5,7,10,14,22,35,80):
        for i in range(7):
            a,b=stars(r)
            t,u=F(rng.randrange(1,13),20),F(rng.randrange(1,13),20)
            a={v:(1-t)*p for v,p in a.items()}
            b={v:(1-u)*p for v,p in b.items()}
            extra=(2,)*(2*r-1)
            a[extra]=t
            b[extra]=u
            ch=binary_channel(a,b)
            k=r+1
            check(ch,(a,b),k)
            assert ch.success>=F(1,12)
            left += ch.success<1
            topups += ch.success<1 and any(v is not None for v in ch.fallback)
            for t in (0,F(1,7),F(1,2),1,2,5,9):
                assert hockey(a,b,t)<=sum(hockey(marginal(a,s),marginal(b,s),t)
                                           for s in ch.scopes)
            assert triangle(a,b)<=sum(triangle(marginal(a,s),marginal(b,s))
                                      for s in ch.scopes)
            noisy+=1
    assert left and topups
    return noisy,left,topups


def obstructions():
    cases=0
    for m in range(2,8):
        for q in range(1,11):
            laws=central_obstruction(m,q)
            d=(m-1)*q
            ch=positive_channel(laws)
            check(ch,laws,d)
            sg=singular_channel(laws)
            check(sg,laws,d)
            assert len(sg.scopes)<=(12 if m==2 else 3*m)
            if m==2:
                check(binary_channel(*laws),laws,d)
            for s in combinations(range(d),d-1):
                z=(0,)*(d-1)
                assert any(z in marginal(law,s) for law in laws[1:])
                cases+=1
    for q in range(1,8):
        pair=central_obstruction(2,q)
        small=binary_extreme_scopes(*pair,q-1)
        assert set(small)==({F(0)} if q>1 else set())
        full=binary_extreme_scopes(*pair,q)
        assert set(full)=={F(0),F(1)}
        assert len(full[F(1)][0])==q and len(full[F(0)][0])==1
    for r in range(2,7):
        assert set(binary_extreme_scopes(*stars(r),1))=={F(0),F(1)}
    return cases


def nonbinary():
    cases = exact_no_axis = overlap_with_axes = 0
    for m in range(3,8):
        for q in range(2,10):
            d=m*(q-1)
            z=(0,)*d
            laws=[]
            for i in range(m):
                a={z:F(i+1,m+2)}
                a.update({z[:j]+(1,)+z[j+1:]:(1-a[z])/(q-1)
                          for j in range(i*(q-1),(i+1)*(q-1))})
                laws.append(a)
            ch=positive_channel(laws)
            check(ch,laws,(m-1)*q)
            if d>(m-1)*q:
                assert len(ch.scopes)==m and ch.success<1
                overlap_with_axes+=1
            revised=list(laws)
            # Model 0 now has no exclusive word.
            revised[0]={z:F(1,4),next(v for v in laws[1] if v!=z):F(3,4)}
            ch=positive_channel(revised)
            check(ch,revised,(m-1)*q)
            assert ch.success==1
            exact_no_axis+=1
            cases+=1
    return cases,overlap_with_axes,exact_no_axis


def renyi():
    cases=0
    for q in range(4,8):
        d=2*q-3
        a,b=stars(q-1)
        eta=F(1,5000+q)
        a={v:(1-eta)*p for v,p in a.items()}
        b={v:(1-eta)*p for v,p in b.items()}
        common=(2,)*d
        a[common]=b[common]=eta
        def affinity(p,r):
            return sum(sqrt(float(z*r.get(v,0))) for v,z in p.items())
        assert abs(affinity(a,b)-float(eta))<1e-12
        for s in combinations(range(d),q):
            affine=affinity(marginal(a,s),marginal(b,s))
            assert affine>=1-(q-1)/(2*(q-2))-1e-12
            cases+=1
    return cases


if __name__=="__main__":
    ec=primary_pairs()
    sp=structured_pairs()
    ob=obstructions()
    mo=nonbinary()
    re=renyi()
    print("A118 PASS: finite pairs=%d (exact width=%d); structured pairs=%d,"
          " nontrivial channels=%d, common-mass topups=%d; omitted-coordinate"
          " obstructions=%d; multi families=%d, overlapping axis cases=%d,"
          " no-axis exact cases=%d; Renyi scopes=%d" % (ec+sp+(ob,)+mo+(re,)))
