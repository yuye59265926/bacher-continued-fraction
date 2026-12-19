#!/usr/bin/env python3
"""Author replay #492: independent exact rank, derivative and interval controls."""
from fractions import Fraction as F
from itertools import product
from rank_projection_connector import pi_bounds, projection_rank, ranked_energy, root, verify


def rank_and_derivative():
    rank=der=0
    for j,i,k in product(range(1,20), range(1,10), range(1,10)):
        t,u,v=F(j,20),F(i,10),F(k,10)
        a,b=1-t,t
        s=a*u+b*v
        pos=lambda x:max(F(0),x)**2
        got=projection_rank(t,u,v)
        assert got==(pos(s)-pos(s-a)-pos(s-b)+pos(s-1))/(2*a*b)
        assert got+projection_rank(t,1-u,1-v)==1
        assert got==projection_rank(1-t,v,u)
        rank+=1
        if t>=F(1,2) or s in (a,b):continue
        if s>a:
            u,v=1-u,1-v
            s=1-s
        vel=v-u
        if s<b:
            direct=s*vel/(a*b)-s*s*(a-b)/(2*a*a*b*b)
            density=s/(a*b)
            width=s/b
            mid=width/2
        else:
            direct=(vel-F(1,2))/a+(s-b/2)/(a*a)
            density=1/a
            width=F(1)
            mid=F(1,2)
        assert direct==density*(vel-(mid-s)/a)
        qq=projection_rank(t,u,v)
        lam=b/(2*a)
        assert density**2*width**2/(12*a*a)==min(1,(qq/lam)**2)/(12*a**4)
        der+=1
    assert projection_rank(0,"3/7","1/3")==F(3,7)
    assert projection_rank(1,"3/7","1/3")==F(1,3)
    # Same-marginal but dependent endpoints: not really uniform in the middle.
    assert projection_rank("1/2","1/4","1/4")==F(1,8)
    print(f"{rank} exact rank/reflection checks and {der} conditional-derivative/variance checks; dependent-input negative control")


def intervals():
    a,b=ranked_energy("arcsine",bins=512)
    assert F("0.17751195")<a/8<=b/8<F("0.17751198")
    p,P=pi_bounds()
    assert b*6/(p*p)<F("0.86331475")
    A,B=ranked_energy("arcsine",bins=32)
    assert A<a and b<B
    l,h=ranked_energy("polynomial",[0,1],bins=128)
    x,X=root(F(3))
    e=(1-1/(3*x))**2/3
    E=(1-1/(3*X))**2/3
    assert l<e<E<h
    l2,h2=ranked_energy("polynomial",[7,-2],bins=128)
    assert max(4*l,l2)<=min(4*h,h2)
    assert ranked_energy("polynomial",[9],bins=16)==(0,0)
    for bad in ({"mode":"rank","t":-1,"u":1,"v":0},
                {"kind":"arcsine","order":2},{"kind":"polynomial","bins":0}):
        try: verify(bad)
        except ValueError: pass
        else: raise AssertionError("illegal program input accepted")
    print(f"exact intervals: trial transport between {float(a/8):.12f} and {float(b/8):.12f}, ratio < 0.86331475")
    print("uniform closed formula, affine scaling, constant mode and 3 rejected inputs checked")


if __name__=="__main__":
    rank_and_derivative()
    intervals()
