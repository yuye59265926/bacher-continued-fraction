"""Author replay #596/A119. Requires A118 erasure_channels.py."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from random import Random

from erasure_channels import marginal
from surplus_channel import (from_one_coordinate_surplus,neutralizing_coefficients,
                             ring_adaptive_word,ring_channel,ring_laws,
                             ring_survival)


def target(law,rate):
    res={v:p*rate for v,p in law.items() if rate>0}
    if rate<1:
        res[None]=1-rate
    return res


def verify(ch,laws,k):
    assert all(len(s)<=k for s in ch.scopes)
    for law in laws:
        assert ch.apply(law)==target(law,ch.success)
    m=len(laws)
    # Also verifies the same experiment simulates a mixture, not just models.
    mixture=defaultdict(F)
    for h,law in enumerate(laws):
        for v,p in law.items():
            mixture[v]+=p*F(2*(h+1),m*(m+1))
    assert ch.apply(mixture)==target(mixture,ch.success)


def cone():
    rng=Random(20261220)
    count=zeros=0
    for m in range(2,12):
        for _ in range(37):
            n=rng.randrange(2,12)
            rays=[tuple(F(rng.randrange(1,21),rng.randrange(1,21)) for _ in range(m))
                  for j in range(n)]
            c=[F(rng.randrange(1,21),rng.randrange(1,21)) for j in range(n)]
            d=[F(rng.randrange(0,21),rng.randrange(1,21)) for j in range(n)]
            x=tuple(sum(w*v[j] for w,v in zip(c,rays)) for j in range(m))
            tt=neutralizing_coefficients(x,rays,d,c)
            assert sum(tt)<=1 and min(tt)>=0
            assert tuple(sum(t*(x[j]+s*v[j]) for t,s,v in zip(tt,d,rays))
                         for j in range(m))==x
            count+=1
            zeros+=sum(tt)==1
    assert zeros
    return count,zeros


def tilted_models(m,q):
    zero=(0,)*(m*(q-1))
    laws=[]
    for h in range(m):
        base=F(h+2,m+4)
        a={zero:base}
        a.update({zero[:j]+(1,)+zero[j+1:]:(1-base)/(q-1)
                  for j in range(h*(q-1),(h+1)*(q-1))})
        laws.append(a)
    return zero,tuple(laws)


def models():
    cases,all_positive,rand=0,0,0
    for m in range(3,10):
        for q in (2,3,4,m+1,m+5,m+12):
            z,laws=tilted_models(m,q)
            k=(m-1)*q
            ch=from_one_coordinate_surplus(laws)
            verify(ch,laws,k)
            assert len(ch.scopes)<=(3*m if m==3 else 2*m)
            cases+=1
            if q>m:
                leads=[]
                for (tag,o),(accept,dst) in ch.primary.items():
                    if accept and z in dst:
                        s=ch.scopes[tag]
                        y=[marginal(p,s)[o] for p in laws]
                        x=[p[z] for p in laws]
                        larger=[j for j in range(m) if y[j]>x[j]]
                        assert len(larger)==1 and all(y[j]>=x[j] for j in range(m))
                        leads.extend(larger)
                assert sorted(leads)==list(range(m))
                all_positive+=1
    rng=Random(596)
    for m in range(2,11):
        for j in range(13):
            q=rng.randrange(3,25)
            n=m*q
            zero=(0,)*n
            shared=(zero,)+(tuple(1 if j==0 else 0 for j in range(n)),)
            laws=[]
            for h in range(m):
                rows=list(shared[:rng.randrange(3)])
                for r in range(h*q+2,(h+1)*q):
                    rows.append(zero[:r]+(1,)+zero[r+1:])
                w=[rng.randrange(1,999) for _ in rows]
                laws.append({v:F(x,sum(w)) for v,x in zip(rows,w)})
            ch=from_one_coordinate_surplus(laws)
            verify(ch,laws,(m-1)*q)
            assert ch.success>=F(1,12 if m==2 else 3*m if m==3 else 2*m)
            rand+=1
    return cases,all_positive,rand


def pure_average(laws,s):
    hits=defaultdict(list)
    for i,p in enumerate(laws):
        for z,mass in marginal(p,s).items():
            hits[z].append(mass)
    return sum(mass[0] for mass in hits.values() if len(mass)==1)/len(laws)


def rings():
    scopes=channels=adaptive=0
    for m,q in ((2,2),(2,4),(2,5),(3,2),(3,3),(3,4),(4,2),(4,3),(5,2),(5,3)):
        dim=1+m*(q-1)
        for delta in (F(1,3),F(2,3),F(7,8)):
            laws=ring_laws(m,q,delta)
            for k in range(dim+1):
                exact=max(pure_average(laws,s) for s in combinations(range(dim),k))
                scopes+=__import__('math').comb(dim,k)
                rate,_=ring_survival(m,q,k,delta)
                assert exact==rate
                ch=ring_channel(m,q,k,delta)
                verify(ch,laws,k)
                assert ch.success==rate
                channels+=1
            for law in laws:
                for v in law:
                    queried=[]
                    def read(j):
                        queried.append(j)
                        return v[j]
                    assert ring_adaptive_word(m,q,read)==v and len(queried)==q
                    adaptive+=1
    for m in range(2,10):
        q=m+7
        rate,_=ring_survival(m,q,q,F(1,4))
        assert rate==F(1,m)
        rate,_=ring_survival(m,q,(m-1)*q,F(1,4))
        assert rate==1-F(1,m)+F(m-2,4*m*(q-1))
    return scopes,channels,adaptive


if __name__=="__main__":
    c=cone()
    m=models()
    r=rings()
    print("A119 PASS: cone certificates=%d, exact-cell shortcuts=%d;"
          " tilted families=%d, all-surplus-positive centers=%d, mixed families=%d;"
          " exact ring scope checks=%d, ring channels=%d, adaptive words=%d" % (c+m+r))
