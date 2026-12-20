"""Author replay for #576. Put beside renewal_bifurcation.py."""
from fractions import Fraction as F
from itertools import product
from renewal_bifurcation import (MU,C,age_parameters,observed_zero,profile,
                                 residual_zero,pole_order,phase_type,jet)


def cut(word,p,s):
    if not word:
        return F(1)
    out=F(0)
    for cuts in product((False,True),repeat=len(word)-1):
        z=F(1)
        lo=0
        for end,c in enumerate(cuts+(True,),1):
            if c:
                z*=p(word[lo:end])
                lo=end
        out+=(-(1-s))**sum(cuts)*z
    return out/s**(len(word)-1)


def p_word(word,rates,pi):
    v=list(pi)
    for a in word:
        row=[F(0)]*len(pi)
        for j,z in enumerate(v):
            if a:
                row[0]+=z*(1-rates[j])
            else:
                row[min(j+1,len(pi)-1)]+=z*rates[j]
        v=row
    return sum(v)


def q_word(T,w):
    if not w:
        return F(1)
    starts=[i for i,a in enumerate(w) if a]
    if not starts:
        return T[len(w)]
    before,after=starts[0],len(w)-1-starts[-1]
    v=(T[before]-T[before+1])*(T[after]-T[after+1])/(1-T[1])
    for i,j in zip(starts,starts[1:]):
        n=j-i-1
        v*=(T[n]-2*T[n+1]+T[n+2])/(1-T[1])
    return v


def main():
    x=jet()
    assert x==(F(15195,4624),F(221491,138720),-F(221491,455850),F(63211,255276))
    cgrad=(F(19,50),F(4639,10500),-F(10301,5250),F(201,140))
    e=F(1,10**7)
    base,_=profile(0,1)
    now,_=profile(e,1)
    assert base==(F(1),-F(7,10),-F(19,50),-F(41,50),F(9,10))
    assert all(abs((base[i]-now[i])/e-cgrad[i-1])<F(1,10**4) for i in range(1,5))
    print("analytic root-jet exact constants and rational finite-step control")
    cases=0
    for eps in (F(1,100),F(1,1000),F(1,10000)):
        for S in (1-eps,1-F(12,25)*eps,1+eps):
            rates,pi=age_parameters(eps)
            assert rates[4]!=rates[3]
            P=lambda w: p_word(w,rates,pi)
            T=[residual_zero(eps,S,i) for i in range(7)]
            for n in range(6):
                assert P((0,)*n)==observed_zero(eps,n)
                for w in product((0,1),repeat=n):
                    assert cut(w,P,S*eps)==q_word(T,w)
                    cases+=1
    print(cases,"finite words: direct signed cuts versus quartic renewal reconstruction")
    ctr=0
    for eps in (F(1,10**3),F(1,10**4),F(1,10**5),F(1,10**6)):
        lo=1-F(49,100)*eps
        hi=1-F(12,25)*eps
        assert pole_order(eps,lo)[0]=="complex-larger"
        assert pole_order(eps,hi)[0]=="real-larger"
        ctr+=2
    print(ctr,"exact Sturm comparisons bracketing the local tie")
    # Signed difference of two scalar geometrics realized with an upper-triangular PH block.
    pi,Q,labels=phase_type([F(3,2),0],[[F(1,2),F(1,4)],[0,F(1,4)]],[0,1])
    assert sum(pi)==1 and all(sum(row)==1 and min(row)>=0 for row in Q)
    assert all(sum(pi[i]*Q[i][j] for i in range(3))==pi[j] for j in range(3))
    y=list(Q[0][1:])
    assert Q[0][0]==0
    for n in range(1,21):
        assert sum(y[i]*Q[i+1][0] for i in range(2))==F(3,2)*(F(1,2)**n-F(1,4)**n)
        y=[sum(y[i]*Q[i+1][j+1] for i in range(2)) for j in range(2)]
    print("20 exact phase-type gap checks and stationary renewal model")


if __name__=="__main__":
    main()
