"""#621 author replay. Run with A143 and A144 in the same directory."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from dpp_color_inspect import color_stats,det,palm_pattern
from dpp_color_saddle import cumulant_contraction,first_order_pattern,zero_edge_correction


def scenarios():
    for a in (F(1,4),F(1,3),F(1,2),F(2,3),F(3,4)):
        n=12
        u=int(n*a)
        K=[[a if i==j else F(0) for j in range(n)] for i in range(n)]
        C=[list(range(n))]
        G,v=cumulant_contraction(K,C)
        assert v==(1-2*a,) and G==( (1/(n*a*(1-a)),), )
        for i in range(3):
            for bit in (0,1):
                p,h=first_order_pattern(K,C,[u],[(i,bit)],(G,v))
                assert h==0 and p==(a if bit else 1-a)
        t,off,di=zero_edge_correction(K,C,0,1)
        assert t==-a*(1-a)/n and off==0 and di==-t
    return 35


def multicolor():
    z=(F(1,3),F(2,3),F(2,3))
    K=[[a*b for b in z] for a in z]
    C=((0,),(1,))
    mu,S=color_stats(K,C)
    G,v=cumulant_contraction(K,C)
    samples=(((1,0),F(1,9)),((0,1),F(4,9)),((0,0),F(4,9)))
    expected=tuple(sum(G[j][h]*p*(x[i]-mu[i])*(x[j]-mu[j])*(x[h]-mu[h])
                       for j,h in product(range(2),repeat=2) for x,p in samples)
                   for i in range(2))
    assert v==expected
    K=[[ (F(1,3) if i<6 else F(3,4)) if i==j else F(0)
         for j in range(10)] for i in range(10)]
    C=(range(6),range(6,10))
    G,v=cumulant_contraction(K,C)
    assert v==(F(1,3),-F(1,2)) and G[0][1]==0
    assert first_order_pattern(K,C,[2,3],[(0,1),(1,1),(6,0)],(G,v))==(F(1,36),-F(1,3))
    assert first_order_pattern(K,C,[3,3],[(0,1)],(G,v))==(F(1,3),F(1,2))
    return 4


def make_block(case):
    # Canonical two-mode pairs p=(1/5,1/5,4/5,4/5), transfer=2/5.
    U=[[F(x,2) for x in row] for row in
       ((1,1,1,1),(1,-1,1,-1),(1,1,-1,-1),(1,-1,-1,1))]
    W=[U[j] for j in ((1,0,2,3) if case==0 else (2,1,0,3))]
    vals=[F(1,5),F(1,5),F(4,5),F(4,5)]
    K=[[F(0) for _ in range(8)] for _ in range(8)]
    for i,j in product(range(4),repeat=2):
        K[i][j]=sum(a*b*p for a,b,p in zip(U[i],U[j],vals))
        K[4+i][4+j]=sum(a*b*(1-p) for a,b,p in zip(W[i],W[j],vals))
        K[i][4+j]=K[4+j][i]=F(2,5)*sum(a*b for a,b in zip(U[i],W[j]))
    return K


def profile(K,X=()):
    out=[F(0) for _ in range(5)]
    for inds in combinations(range(8),4):
        if set(X)<=set(inds):
            p=det([[K[i][j] for j in inds] for i in inds])
            assert p>=0
            out[len(set(inds)&set(range(4)))]+=p
    return out


def conv(a,b):
    x=[F(0) for i in range(len(a)+len(b)-1)]
    for i,j in product(range(len(a)),range(len(b))):
        x[i+j]+=a[i]*b[j]
    return x


def check_blocks():
    K,J=make_block(0),make_block(1)
    u=profile(K)
    assert u==profile(J) and sum(u)==1
    C=[range(4)]
    assert color_stats(K,C)==color_stats(J,C)==((F(2),),((F(16,25),),))
    for i,B in enumerate((K,J)):
        assert B[0][4]==0 and B[0][0]==B[4][4]==F(1,2)
        v,off,di=zero_edge_correction(B,C,0,4)
        assert v==(F(1,25) if i==0 else F(1,16))
        assert off==(0 if i==0 else F(9,400)) and di==F(-1,25)
    out=0
    for B in (K,J):
        a,b,c=(profile(B,S) for S in ((0,),(4,),(0,4)))
        powers=[F(1)]
        v,*_=zero_edge_correction(B,C,0,4)
        for n in range(1,61):
            if n in (12,21,30,50,60):
                h=conv(u,powers)[2*n]
                Ea,Eb,Eab=(conv(x,powers)[2*n]/h for x in (a,b,c))
                observed=Eab-Ea*Eb
                assert abs(n*observed-v)<F(1,30*n)
                out+=1
            powers=conv(powers,u)
    return out


if __name__=='__main__':
    print('exact diagonal and multicolor cumulants/slopes',scenarios(),multicolor())
    print('same-count different-response block controls',check_blocks())
