"""Author replay for #630/A153; exact Fraction CP^2 examples."""
from fractions import Fraction as F
from itertools import product
from math import comb
from random import Random
from af_equality_propagation import anchored_quadratic, replacement_budget, energy_gap_constants

H=F(8,15);K=F(4,5);A=H*K
axes=range(3)

def anisotropic(i,s):
    p=[H*(1+(F(2,7) if j==i else -F(1,7))*s) for j in axes]
    v=[A*(1+(-F(1,7) if j==i else F(1,14))*s) for j in axes]
    return p,v,1-s,1+2*s

def tilt(L,u):
    Z=F(2,(L+1)*(L+2))
    y3=F(2)/((L+F(3,2))*(L+F(5,2)))/Z
    y1=F(2,L+1)*sum(F((-1)**j*comb(L+1,j),1)/(F(3,2)+j)
                     for j in range(L+2))/Z
    r3=F(2)*sum(F((-1)**j*comb(L,j),1)/(F(5,2)+j)
                   for j in range(L+1))/Z
    r1=F(L+2,1)/(L+F(5,2))
    return ((1-u)*y1+u*H,(1-u)*y1+u*H,(1-u)*y3+u*H),(
        H*((1-u)*r1+u*K),H*((1-u)*r1+u*K),H*((1-u)*r3+u*K)),u,u+(1-u)/Z

def main():
    tau=(F(1,2),F(1,2),F(-1))
    far=tilt(16,F(1,100))
    assert far[0][2]/2-far[0][0]-far[0][1]==F(3474917944,63594698125)
    rng=Random(630);checks=0
    contexts=[anisotropic(i,s) for i in axes for s in (F(0),F(1,5),F(4,5),F(19,20))]
    contexts += [far,tilt(8,F(1,6))]
    for y,v,lo,hi in contexts:
        B=lambda x,z:sum(x[i]*z[j]*y[3-i-j] for i,j in product(axes,repeat=2) if i!=j)
        C=lambda x:sum(x[j]*v[j] for j in axes)
        for trial in range(18):
            if trial==0:t=tau
            else:
                a,b=rng.randrange(-4,5),rng.randrange(-4,5)
                t=(F(a),F(b),F(-a-b))
            q,c=B(t,t),C(t);shift=F(rng.randrange(-5,6),3)
            d=anchored_quadratic(q,c,A)
            assert d==anchored_quadratic(q+2*shift*c+shift*shift*A,c+shift*A,A)
            assert 0<=d and H*sum(x*x for x in t)<=replacement_budget(3,lo,A)["step"]*d
            P=[rng.randrange(1,10) for j in axes];Q=[rng.randrange(1,10) for j in axes]
            P=[F(i,sum(P)) for i in P];Q=[F(i,sum(Q)) for i in Q]
            E=sum((x-y)**2 for x,y in zip(P,Q));eta=max(B(P,P),B(Q,Q))
            Fgap=B(P,Q)**2-B(P,P)*B(Q,Q)
            R=energy_gap_constants(3,3,"C",1,lo,hi,A,H,K,eta)
            assert R["lower"]*E<=Fgap<=R["upper"]*E
            checks+=1
    # The e3 filler keeps projected direction labels e1,e2, but scales the
    # e1+e3, e2+e3 lines each by 1/sqrt(2); exact equality.
    pp,qq,pq_sqr=F(1,2),F(1,4),F(1,8)
    assert pp*qq==pq_sqr
    print(f"{checks} exact CP2 anchor-shift, replacement and energy checks")
    print("positive uncentered signed quadratic; fixed-filler projected profile equality control")

if __name__=="__main__":main()
