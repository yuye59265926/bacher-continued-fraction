"""Author replay for #602. Put next to random_pilot_tomography.py."""
from fractions import Fraction as F
from itertools import product
import random
from random_pilot_tomography import (
    dot,norm_inf,quantile_halves,plan,invert_contrasts,finite_pilots,
    recover,recover_from_pilots,matching_upper,
)


def theory_gap(anchors,v,M,block=None):
    return max(abs(dot(a,v)) for a in anchors)>=norm_inf(v)/F(2*M*(block or len(v)))


def exact(c,v):
    return lambda a: [(dot(a,c)-dot(a,v),F(1,2)),(dot(a,c)+dot(a,v),F(1,2))]


def main():
    rng=random.Random(6022026)
    split=0
    for m in range(1,19):
        for _ in range(8):
            weights=[rng.randint(0,9) for i in range(m)]
            if not sum(weights):
                continue
            xs=[rng.randint(-9,9) for i in weights]
            tab=list(zip(xs,[F(w,sum(weights)) for w in weights]))
            c,g=quantile_halves(tab)
            den=sum(weights)*2
            words=sorted(x for x,w in zip(xs,weights) for _ in range(2*w))
            expected_low=F(sum(words[:den//2]),den//2)
            expected_high=F(sum(words[den//2:]),den//2)
            assert (c,g)==((expected_low+expected_high)/2,(expected_high-expected_low)/2)
            split+=1
    inversions=0
    for d in range(2,21):
        for j in range(10):
            a=finite_pilots(d,1,3,rng)[0]
            p=plan(a,F(rng.randint(1,100),7),j%d)
            assert len(p.rows)==d-1 and all(sum(map(abs,b))<=1 for b in p.rows)
            x=tuple(F(rng.randint(-8,8),rng.randint(1,7)) for _ in a)
            assert invert_contrasts(p,dot(a,x),[dot(b,x) for b in p.rows])==x
            inversions+=1
    discrete=0
    for d in (2,3,4):
        for M in (2,3):
            vals=range(1-2*M,2*M,2)
            A=[tuple(F(y,sum(map(abs,ns))) for y in ns)
               for ns in product(vals,repeat=d)]
            vectors=[(1,)+(0,)*(d-1),(1,)*d,tuple((-1)**j*(j+1) for j in range(d))]
            vectors.extend(tuple(rng.randint(-5,5) for _ in range(d)) for _ in range(7))
            for v in vectors:
                if not norm_inf(v):
                    continue
                bad=sum(not theory_gap([a],v,M) for a in A)
                assert bad*M<=len(A)
                discrete+=1
    good_exact=good_noisy=multi=small=blocked=0
    for d in range(2,16):
        for k in range(28):
            t=(k%5)+1
            M=(k%4)+2
            groups=1+((k//2)%(min(d,5)))
            block=(d+groups-1)//groups
            seed=rng.randrange(10**8)
            c=tuple(F(rng.randint(-17,17),11) for _ in range(d))
            v=tuple(F(rng.randint(-12,12),7) * (1 if k%8 else F(1,1000000))
                    for _ in range(d))
            if k%4==2:
                v=(v[0] or F(1),)+(F(0),)*(d-1)
            e=F((k%9)+1,101)
            row_calls=[]
            def noisy(a):
                row_calls.append(a)
                s,g=dot(a,c),abs(dot(a,v))
                return [(x+F(rng.randint(-12,12),12)*e,F(1,4))
                        for x in (s-g,s+g) for repeat in range(2)]
            h=recover(d,exact(c,v),t=t,M=M,groups=groups,seed=seed,pivot=k%d)
            w=recover(d,noisy,t=t,M=M,groups=groups,seed=seed,pivot=k%d)
            assert len(row_calls)==d+groups*t-1 and tuple(row_calls[:groups*t])==w.pilots
            assert h.pilots==w.pilots
            assert all(sum(map(abs,a))<=1 for a in row_calls)
            if theory_gap(w.pilots,v,M,block):
                assert matching_upper(c,v,h)==0
                good_exact+=1
                C=(8 if groups*t==1 else 16)*w.plan.beta+10
                assert matching_upper(c,v,w)<=C*e
                good_noisy+=1
                multi+=groups*t>1
                blocked+=groups>1
                small+=norm_inf(v)<e
    a=(F(1,3),)*3
    v=(0,1,-1)
    c=(0,0,0)
    w=recover_from_pilots([a],12,exact(c,v))
    assert w.halfgap==(F(-2,3),F(1,3),F(1,3)) and matching_upper(c,v,w)>0
    pilots=[(0,1,0),a]
    calls=[]
    def ambiguous(a0):
        calls.append(a0)
        if len(calls)<=2:
            gap=F(len(calls),3)
            return [(-gap,F(1,2)),(gap,F(1,2))]
        return exact(c,v)(a0)
    w=recover_from_pilots(pilots,12,ambiguous)
    assert w.chosen==1 and dot(a,v)==0 and theory_gap(pilots,v,2)
    assert matching_upper(c,v,w)<=(16*12+10)*F(2,3)
    print(f"{split} quantile splits; {inversions} linear inverses; {discrete} finite grids; "
          f"{good_exact} exact + {good_noisy} noisy good events "
          f"({multi} several pilots, {blocked} blocked, {small} below-noise inputs); 2 adverse controls")


if __name__=="__main__":
    main()
