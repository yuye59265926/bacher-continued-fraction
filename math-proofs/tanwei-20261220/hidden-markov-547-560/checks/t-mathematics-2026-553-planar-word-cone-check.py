"""Author replay #553; requires planar_word_cone.py and de_refresh_period.py."""
from fractions import Fraction as Q
from itertools import product
from random import Random
from planar_word_cone import shortest_negative,weight,refresh_blocks,finite_bracket,demo_model
from de_refresh_period import block_data,periodic_witness


def exhaustive(T,L,V,depth):
    for n in range(1,depth+1):
        for w in product(range(len(L)),repeat=n):
            if weight(T,L,V,w)<0:
                return n
    return None


def signed_controls():
    # Both zero-observer boundary rays and two interior rays must survive.
    V=((1,0),)+( (1,), )*4
    L=((1,0),)+( (1,), )*4
    T=[[( (1,1),(0,1) ), ((1,),(-1,)), ((1,),(1,)), ((0,),(-1,)), ((0,),(1,))]]
    T.extend([[((0,0),)]+[((0,),)]*4 for _ in range(4)])
    A=shortest_negative(T,L,V,3)
    assert A["length"]==3 and A["peak_per_label"]==4 and A["weight"]<0
    # A pure boundary ray cannot be dropped even if there is no interior one.
    A=shortest_negative(((( (0,-1),(1,0) ),),),((1,0),),((1,0),),3)
    assert A["length"]==3 and A["weight"]==-1
    rng=Random(553)
    for trial in range(120):
        n=2+trial%2
        d=tuple(1+rng.randrange(2) for _ in range(n))
        T=tuple(tuple(tuple(tuple(Q(rng.randrange(-2,3),1+rng.randrange(3))
                                  for _ in range(db)) for _ in range(da))
                      for db in d) for da in d)
        L=tuple(tuple(Q(rng.randrange(1,3)) for _ in range(da)) for da in d)
        V=tuple(tuple(Q(rng.randrange(0,3)) for _ in range(da)) for da in d)
        a=shortest_negative(T,L,V,6)
        assert a["length"]==exhaustive(T,L,V,6)
        if a["word"] is not None:
            assert weight(T,L,V,a["word"])==a["weight"]<0
    return 120


def demo_controls():
    P,pi,a=demo_model()
    B=block_data(P,pi,a,Q(1,10))
    d=B["period0"][0][0]
    assert -64*d*d/B["discriminant_derivative"]==Q(1,20) # L_*^2 / pi_const^2
    for N,n,g in ((100,8,5),(1000,23,12),(10000,71,36),(100000,223,112),(1000000,704,352)):
        t=Q(1,10)+Q(1,N)
        T,L,V=refresh_blocks(P,pi,a,t)
        z=shortest_negative(T,L,V,n)
        assert z["length"]==n and z["nonnegative_through"]==n-1
        assert shortest_negative(T,L,V,n-1)["word"] is None
        if n<=8:
            assert exhaustive(T,L,V,n)==n
        h=periodic_witness(B,t,200)
        assert h["length"]-n in (1,2)
        latent=min(shortest_negative(T,(eye,eye),V,n)["length"] or n
                   for eye in ((1,0),(0,1)))
        assert latent==g
        print("overshoot, observed first, periodic first, latent first:",Q(1,N),n,h["length"],g)
    for n in (25,50,100,200,400):
        lo,hi=finite_bracket(P,pi,a,n,26)
        assert Q(1,10)<lo<hi and hi-lo==Q(1,2**26)
        left=shortest_negative(*refresh_blocks(P,pi,a,lo),n)
        right=shortest_negative(*refresh_blocks(P,pi,a,hi),n)
        assert left["word"] is None and right["word"] is not None
        print("window, scaled midpoint bias:",n,float((lo+hi-2*Q(1,10))*n*n/2))


def main():
    assert signed_controls()==120
    demo_controls()
    print("PASS ray controls, 120 exhaustive comparisons, five shortest lengths, five finite brackets")


if __name__=="__main__":
    main()
