#!/usr/bin/env python3
"""Author replay for TV #483. This check imports hmm_kl_interval.py from transfer-tools."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product
from random import Random
from hmm_kl_interval import Model, certificate, kl_bounds, log_fraction

def dec(x):
    return D(x.numerator)/D(x.denominator) if isinstance(x,F) else D(x)

def iid(p):
    return {"-":[[1-p]],"+":[[p]]}

def lumped_markov(p,q):
    return {"-":[[1-p,0],[q,0]],"+":[[0,p],[0,1-q]]}

def sign_model(rho,eps):
    return {str(y):[[(1+rho*s*t)*(1+eps*t*y)/4 for t in (-1,1)] for s in (-1,1)]
            for y in (-1,1)}

def raw_coeffs(rho,w):
    # Direct polynomial multiplication, retaining orders 0,1,2 in epsilon.
    v=[[F(1,2),F(0),F(0)] for _ in range(2)]
    for y in w:
        v=[[sum((1+rho*s*t)*(v[i][k]+(v[i][k-1]*t*y if k else 0))/4
                for i,s in enumerate((-1,1))) for k in range(3)] for t in (-1,1)]
    return [sum(x[k] for x in v) for k in range(3)]

def hidden_exact_checks():
    total=0
    for rho in (F(1,8),F(1,3),F(1,2),F(4,5),F(99,100)):
        for h in range(1,8):
            b=F(0)
            for w in product((-1,1),repeat=h):
                a,linear,x=raw_coeffs(rho,w)
                assert a==F(1,2**h) and not linear
                xx=a*sum(rho**(j-i)*w[i]*w[j] for i in range(h) for j in range(i+1,h))
                assert xx==x
                b+=x*x/(2*a)
                total+=1
            assert b==sum((h-j)*rho**(2*j) for j in range(1,h))/2
        cinf=rho**2/(2*(1-rho**2))
        for k in range(1,20):
            assert cinf-sum(rho**(2*j) for j in range(1,k+1))/2==cinf*rho**(2*k)
    return total

def true_kl(pp,qq):
    return sum(dec(x)*(dec(x)/dec(qq[a])).ln() for a,x in pp.items())

def conditional_value(P,Q,depth):
    P=Model(P);Q=Model(Q)
    terms=[]
    for w in product(P.a,repeat=depth):
        a=P.pi;b=Q.pi
        for y in w:
            a=P.step(a,y);b=Q.step(b,y)
        terms.append(dec(sum(a))*true_kl(P.predict(a),Q.predict(b)))
    return sum(terms)

def clones(P):
    ls=[F(1,3),F(2,3)]
    return {a:[[P[a][i][j]*ls[l] for j in range(len(B)) for l in range(2)]
               for i in range(len(B)) for k in range(2)] for a,B in P.items()}

def run():
    rng=Random(483)
    nlog=0; nc=0; boxes=0
    qty=hidden_exact_checks()
    with localcontext() as ctx:
        ctx.prec=100
        for _ in range(210):
            x=F(rng.randrange(1,10**6),rng.randrange(1,10**6))*F(2)**rng.randrange(-30,31)
            a,b=log_fraction(x,rng.randrange(7,23))
            assert dec(a)<=dec(x).ln()<=dec(b)
            nlog+=1
        for p,q in ((F(1,3),F(2,5)),(F(2,5),F(1,7)),(F(5,11),F(1,99))):
            for k in (0,1,3):
                I=certificate(iid(p),iid(q),k,16)
                true=true_kl({'+':p,'-':1-p},{'+':q,'-':1-q})
                assert dec(I["KL_rate_lower"])<=true<=dec(I["KL_rate_upper"])
                if k: assert I["history_tail_error"]==0
                nc+=1
        for a,b,c,d in ((F(1,11),F(7,11),F(1,4),F(1,10)),
                        (F(9,13),F(3,11),F(1,5),F(1,3)),
                        (F(1,13),F(1,13),F(1,19),F(3,19))):
            P,Q=lumped_markov(a,b),lumped_markov(c,d)
            for k in (0,1,3):
                I=certificate(P,Q,k,13)
                true=conditional_value(P,Q,1)
                assert dec(I["KL_rate_lower"])<=true<=dec(I["KL_rate_upper"])
                if k: assert I["history_tail_error"]==0
                assert dec(I["disjoint_word_lower"])<=true
                nc+=1
        for rho,eps in ((F(1,10),F(1,15)),(F(1,4),F(2,7)),(F(2,5),F(1,7))):
            P=sign_model(rho,eps)
            Q=sign_model(F(0),F(0))
            E=certificate(P,clones(P),1,10)
            assert E["exactly_equal"] and E["KL_rate_upper"]==0
            longer=conditional_value(P,Q,9)
            for k in range(1,6):
                I=certificate(P,Q,k,15)
                assert dec(I["KL_rate_lower"])<longer<dec(I["KL_rate_upper"])
                boxes+=1
        # Two distinct 2-state noncommuting edge-emitting models and no statewise emission assumption.
        A={"0":[["1/8","1/4"],["1/9","1/6"]],
           "1":[["1/4","3/8"],["1/3","7/18"]]}
        B={"0":[["1/8","1/8"],["3/10","1/10"]],
           "1":[["3/8","3/8"],["2/5","1/5"]]}
        for k in range(2,6):
            for P,Q in ((A,B),(B,A)):
                I=certificate(P,Q,k,15)
                later=conditional_value(P,Q,8)
                assert dec(I["KL_rate_lower"])<=later<=dec(I["KL_rate_upper"])
                boxes+=1
        # Nonzero cubic KL asymmetry constant 9/8 at p=1/3.
        p=F(1,3)
        for m in (100,200,400):
            v=F(1,m)
            p0={"+":p,"-":1-p};p1={"+":p+v,"-":1-p-v}
            l,u=kl_bounds(p1,p0,25);a,b=kl_bounds(p0,p1,25)
            assert F(9,8)-F(6,m) < (l-b)/v**3 <= (u-a)/v**3 < F(9,8)+F(6,m)
    print(qty,"exact HMM raw-word jets;",nlog,"rational log enclosures;",nc,"known-rate interval cases.")
    print(boxes,"independent long-vs-short conditional checks; 3 state-split equality checks; 3 asymmetric cubic checks.")
if __name__=="__main__":
    run()
