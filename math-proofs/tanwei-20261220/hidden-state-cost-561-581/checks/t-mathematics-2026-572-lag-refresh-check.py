"""Author replay for #572; put next to lag_refresh.py and run this file."""
from fractions import Fraction as F
from itertools import product
from collections import defaultdict
from random import Random
import lag_refresh as u


def partition(word,p,t,degenerate=False):
    total=F(1) if not word else F(0)
    if not word:
        return total
    for cuts in product((False,True),repeat=len(word)-1):
        v=F(1)
        a=0
        for i,cut in enumerate(cuts+(True,),1):
            if cut:
                v*=p(word[a:i])
                a=i
        c=sum(cuts)
        total+=v*((-t)**c/(1-t)**(len(word)-1) if degenerate
                  else t**c*(1-t)**(len(word)-1-c))
    return total


def hmm_word(word,pi,rows,s=F(1)):
    v=pi
    for a in word:
        z=defaultdict(F)
        for i,x in v.items():
            for j,w in rows[i].items():
                if j[0][-1]==a:
                    z[j]+=x*s*w
        if s<1:
            mass=sum(v.values())*(1-s)
            for j,p in pi.items():
                if j[0][-1]==a:
                    z[j]+=mass*p
        v=z
    return sum(v.values(),F(0))


def cap_case(k,s,seed,words):
    n=2**k
    rng=Random(seed)
    a=2/s
    B=a**(k-1)/s
    L=8*B
    eps=s**k/(72*2**(k-1))
    offsets=list(F(rng.randrange(-10,11),10)*eps for _ in range(n))
    shift=lambda i,b: (2*i+b)%n
    raw=lambda i,b: (1+offsets[i]*(2*b-1))/2
    mat=[[F(int(i==j)) for j in range(n)] for i in range(n)]
    for i in range(n):
        for b in (0,1):
            j=shift(i,b)
            mat[j][i]-=raw(i,b)
    eq=[mat[i]+[F(0)] for i in range(n-1)]+[[F(1)]*n+[F(1)]]
    for j in range(n):
        q=next(i for i in range(j,n) if eq[i][j])
        eq[j],eq[q]=eq[q],eq[j]
        d=eq[j][j]
        eq[j]=[x/d for x in eq[j]]
        for i in range(n):
            if i!=j:
                d=eq[i][j]
                eq[i]=[x-d*y for x,y in zip(eq[i],eq[j])]
    pi=[row[-1] for row in eq]
    assert min(pi)>0
    def norm(z):
        return max(a**j*sum(abs(sum(z[i] for i in range(x,n,2**(k-j))))
                              for x in range(2**(k-j)))
                   for j in range(k))
    for w in words:
        v=pi[:]
        for b in w:
            y=[F(0)]*n
            for i,x in enumerate(v):
                y[shift(i,b)]+=x*raw(i,b)
            m=sum(y)
            v=[(x-(1-s)*m*p)/s for x,p in zip(y,pi)]
            assert m>0 and sum(v)==m
            assert norm([x-m*p for x,p in zip(v,pi)]) <= L*m


def main():
    words=[w for n in range(7) for w in product((-1,1),repeat=n)]
    hits=0
    for k in range(1,6):
        for eps,s in [(F(1,5),F(4,5)),(F(1,11),F(2,5)),(F(3,8),F(1,2))]:
            p=lambda word: u.observed(word,k,eps)
            for word in words:
                assert u.signed_probability(word,k,eps,s)==partition(word,p,1-s,True)
                hits+=1
    print(hits,"subset-cut vs compact recurrence identities")
    builds=0
    for k,eps,s,r in [(1,F(1,4),F(1,4),None),(2,F(1,4),F(3,4),F(1,3)),
                      (3,F(1,1000),F(1,3),None),(4,F(1,200),F(3,5),None)]:
        pi,rows=u.compile_hmm(k,eps,s,r)
        assert len(pi)<=k*2**k and sum(pi.values())==1
        for i,row in rows.items():
            assert min(row.values())>=0 and sum(row.values())==1
        for i in pi:
            assert sum(pi[j]*rows[j].get(i,0) for j in pi)==pi[i]
        for w in words:
            assert hmm_word(w,pi,rows)==u.signed_probability(w,k,eps,s)
            assert hmm_word(w,pi,rows,s)==u.observed(w,k,eps)
            builds+=2
    print(builds,"residual/freshened HMM exact identities, including rational endpoint")
    assert u.classify(2,F(1,4),F(3,4))=="endpoint"
    assert u.margin(2,F(1,4),F(3,4),F(1,3))==0
    assert u.bracket(2,F(1,4),12)==(F(3,4),)*2
    for k in range(2,9):
        for eps in [F(1,200),F(1,19),F(3,8)]:
            lo,hi=u.bracket(k,eps,12)
            assert hi-lo<=F(1,4096)
            if lo==hi:
                assert u.classify(k,eps,lo)=="endpoint"
            else:
                assert lo==0 or u.classify(k,eps,lo)=="infeasible"
                assert u.classify(k,eps,hi)=="strict"
            s=(lo+hi)/4
            w,q=u.obstruction(k,eps,s)
            assert q<0 and q==u.signed_probability(w,k,eps,s)
            assert u.margin(k,eps,1 if hi==1 else (1+hi)/2,
                            u.rational_floor(k,eps,(1+hi)/2))>0
    print("21 exact 12-bit brackets and finite-word contradictions")
    for radii,want in [([], "strict"),([1,0,0], "endpoint"),([F(9,8)], "infeasible"),
                         ([0,0,F(4,27)], "endpoint"),([0,0,F(3,20)], "infeasible"),
                         ([0,0,F(1,8)], "strict"),([F(1,3),F(1,9)], "endpoint")]:
        assert u.classify_radii(radii)==want
    print("seven generic signed-recurrence radius controls")
    rng=Random(234)
    w2=[tuple(rng.randrange(2) for _ in range(8+j)) for j in range(30)]
    for k in (1,2,3,4):
        for s in (F(1,4),F(2,3),F(1)):
            cap_case(k,s,k*3,w2)
    print("8100 signed-filter cone-prefix checks (12 chains)")
    a,b=u.bracket(3,F(1,1000),20)
    print("k=3, eps=1/1000; signed loss in",a,b)
    for k in (2,3,5,8):
        eps=F(1,1000**k)
        a,b=u.bracket(k,eps,24)
        const=(k**k/(k-1)**(k-1))**(1/k)
        assert abs(float((a+b)*500)-const)<0.01
    print("four non-certifying numerical asymptotic sanity checks")


if __name__=="__main__":
    main()
