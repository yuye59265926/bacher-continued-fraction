"""Author replay for #574. Run next to rod_clock.py."""
from fractions import Fraction as F
from itertools import product
from random import Random
from rod_clock import (partition,split_partition,box_margin,error_budget,
                       active_jet,RodModel,examples)


def series_word(series,w):
    v,Ms,end=series
    for b in w:
        v=[sum(x*Ms[b][i][j] for i,x in enumerate(v)) for j in range(len(v))]
    return sum(x*y for x,y in zip(v,end))


def check_cuts():
    rng=Random(765431)
    hits=0
    for n in range(8):
        for _ in range(8):
            A={(i,j):F(rng.randrange(-6,7),13) for i in range(n)
               for j in range(i+1,min(n+1,i+4))}
            E={I:F(rng.randrange(-4,5),29) for I in A}
            keep=F(rng.randrange(1,7),7)
            total={I:keep**(I[1]-I[0])*A[I]+E[I] for I in A}
            assert partition(n,total)==split_partition(n,A,E,keep)
            hits+=1
    assert box_margin([F(1,16)]*3)==F(1,16)
    assert error_budget(F(2,3),[F(1,16*3**d) for d in range(1,4)])==F(1,16)
    M=examples(False)
    for _ in range(24):
        n=rng.randrange(2,9)
        w=tuple(rng.randrange(2) for _ in range(n))
        A={(i,j):M.activity(w[i:j+1],F(9,5)) for i in range(n-1)
           for j in range(i+1,min(n,i+4))}
        E={I:F((1 if w[0] else -1)*rng.randrange(-3,4),48*3**(I[1]-I[0])) for I in A}
        total={I:F(2,3)**(I[1]-I[0])*A[I]+E[I] for I in A}
        assert partition(n-1,total)==split_partition(n-1,A,E,F(2,3))>0
    print(hits,"general exact split identities; 24 positive mixtures with nonlocal errors")


def gaussian(A,b):
    a=[list(row)+[v] for row,v in zip(A,b)]
    n=len(a)
    for j in range(n):
        i=next(i for i in range(j,n) if a[i][j])
        a[j],a[i]=a[i],a[j]
        z=a[j][j]
        a[j]=[x/z for x in a[j]]
        for i in range(n):
            if i!=j and (v:=a[i][j]):
                a[i]=[x-v*y for x,y in zip(a[i],a[j])]
    return [row[-1] for row in a]


def source_model(eps,aligned):
    rows={}
    states=list(product(range(2),repeat=3))
    weights=[F(1,4),F(-1,2) if aligned else F(1,2),F(1,4)]
    for x in states:
        c=sum(weights[d-1]*eps**d*(2*x[-d]-1) for d in (1,2,3))
        rows[x]=[(1-c)/2,(1+c)/2]
    ixs={x:i for i,x in enumerate(states)}
    A=[[F(i==j) for j in range(8)] for i in range(8)]
    for j,x in enumerate(states):
        for b,p in enumerate(rows[x]):
            A[ixs[x[1:]+(b,)]][j]-=p
    pi=gaussian(A[:-1]+[[F(1)]*8],[F(0)]*7+[F(1)])
    assert sum(pi[i] for i,w in enumerate(states) if w[-1])==F(1,2)
    def observed(w):
        if len(w)<=3:
            return sum(p for x,p in zip(states,pi) if x[:len(w)]==w)
        v=observed(w[:3])
        for i in range(3,len(w)):
            v*=rows[w[i-3:i]][w[i]]
        return v
    return observed


def direct_residual_normalized(p,w,s):
    z=F(0)
    for cuts in product((False,True),repeat=len(w)-1):
        v=F(1)
        lo=0
        for hi,cut in enumerate(cuts+(True,),1):
            if cut:
                v*=p(w[lo:hi])
                lo=hi
        z+=(-(1-s))**sum(cuts)*v
    return z*2**len(w)/s**(len(w)-1)


def main():
    check_cuts()
    count=0
    for level in (True,False):
        model=examples(level)
        for S in (F(2),F(9,5)):
            ser=model.series(S)
            eta,beta=active_jet({d:(d,row) for d,row in model.beta.items()})
            assert eta==1 and beta==model.beta
            for n in range(7):
                for w in product(range(2),repeat=n):
                    assert model.word_prob(w,S)==series_word(ser,w)
                    if n:
                        assert sum(model.word_prob((b,)+w,S) for b in range(2))==model.word_prob(w,S)
                        assert sum(model.word_prob(w+(b,),S) for b in range(2))==model.word_prob(w,S)
                    count+=1
    print(count,"linear-series comparisons and left/right marginal controls")
    r={(a,b):F(3,5) if a==b else F(9,20) for a,b in product(range(2),repeat=2)}
    assert examples(False).floor_margins(F(9,5),r)==(F(4571,131220),F(223,720))
    assert examples(True).floor_margins(2,F(1,2))==(F(0),F(13,64))
    bad=tuple(1 if a=="+" else 0 for a in "++--++--++--++--++")
    assert examples(False).prefixes(bad,F(7,5))[-1]==-F(23273324946907090607,3996561798506898509529088)
    assert examples(True).negative(F(3,2),10) is not None
    h=RodModel((F(1,2),F(1,2)),{1:{w:F(1,4)*(2*w[0]-1)*(2*w[1]-1)
                                    for w in product(range(2),repeat=2)}})
    P=[[F(5,8),F(3,8)],[F(3,8),F(5,8)]]
    assert h.check_hmm(1,[F(1,2)]*2,P,[0,1])
    assert not h.check_hmm(F(2),[F(1,2)]*2,P,[0,1])
    print("exact three-lag separation, finite negative words, HMM positive/negative controls")
    eta,beta=active_jet({1:(2,h.beta[1]),2:(3,examples(True).beta[2]),3:(6,examples(True).beta[3])})
    assert eta==F(3,2) and set(beta)=={2}
    print("multi-length tie and single-clock extraction")
    cnt=0
    for aligned in (True,False):
        for S in (F(2),F(9,5)):
            eps=F(1,10**5)
            p=source_model(eps,aligned)
            model=examples(aligned)
            for w in product(range(2),repeat=5):
                v=direct_residual_normalized(p,w,eps*S)
                L=model.prefixes(w,S)[-1]
                assert abs(v-L)<F(1,1000)
                cnt+=1
    print(cnt,"finite-source rational convergence sanity checks (not the all-word proof)")


if __name__=="__main__":
    main()
