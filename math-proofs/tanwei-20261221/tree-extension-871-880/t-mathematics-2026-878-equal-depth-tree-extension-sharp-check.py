"""Exact author replay for #878. Put the A401 tool alongside this file."""
from fractions import Fraction as Q
from itertools import product,combinations
from pathlib import Path
import runpy

K=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-ultrametric-hilbert-kernel.py")))
kern,prof,amps=(K[k] for k in ("kernel_sq","profile","leaf_amplitudes_squared"))


def main():
    pairs=rows=profiles=0;first={}
    for b,Hs in ((2,(1,2,4,8,16,32,64,128,256)),(3,(2,3,7,17)),(7,(1,5,25))):
        for H in Hs:
            p=prof(b,[1]*H)
            r=p["amplitudes_sq"]
            for k,u in enumerate(r,1):
                assert u==4*k-Q(2*(b+1),b-1)*(1-Q(1,b**k))
            l,u=p["lower_ratio"];a,z=p["kernel_norm_sq"]
            assert l>0 and u*u<=z and a<=z<8
            profiles+=1;rows+=H
            if b==2:first[H]=l
    assert all(first[i]<first[j] for i,j in zip(first,list(first)[1:]))
    assert first[8]**2>2 and first[64]>Q(21,10) and first[256]>Q(9,4)
    for b,rev in ((2,[1,2,3,4]),(3,[Q(1,3),2,Q(1,2)]),
                  (4,[Q(5,7),Q(4,3)]),(2,[Q(1,7),Q(99,7),9,3,5])):
        e=prof(b,rev);r=e["amplitudes_sq"];H=sum(rev)
        assert e["lower_ratio"][0]**2<=e["kernel_norm_sq"][1]<8
        profiles+=1;rows+=len(rev)
        S=[sum(rev[:j]) for j in range(len(rev)+1)]
        leaves=list(product(range(b),repeat=len(rev)))
        for p,q in combinations(leaves,2):
            k=len(rev)-next(i for i,(v,w) in enumerate(zip(p,q)) if v!=w)
            d2=Q(2*b,b-1)*r[k-1]+2*sum(r[:k-1])
            assert kern(H,S[k],0,0)==(d2,d2)==(4*S[k]**2,4*S[k]**2)
            pairs+=1
    # A true irregular weighted tree, three arms, only one with a second split.
    # Vertex identity = path from root (the actual edge topology, not only levels).
    h={():Q(10),(0,):Q(0),(1,):Q(2),(2,):Q(0),
       (1,0):Q(0),(1,1):Q(1),(1,1,0):Q(0),(1,1,1):Q(0)}
    count=len(h)-1
    for u in h:
        if not u:continue
        x,y=h[u],h[u[:-1]]
        n=10
        a,b=kern(10,y,x,y,n);c,d=kern(10,y,x,y,2*n)
        assert 0<a<=c<=d<=b<8*(y-x)**2
        rows+=1
    for p,q in combinations(h,2):
        u=0
        while u<min(len(p),len(q)) and p[u]==q[u]:u+=1
        x,y,m=h[p],h[q],h[p[:u]]
        a,b=kern(10,m,x,y)
        assert 0<=a<=b<=8*(2*m-x-y)**2
        assert kern(10,m,x,y)==kern(10,m,y,x)
        if x==y==0:assert a==b==4*m*m
        pairs+=1
    # Exact two-level binary optimum: row2=z, row1=(1,r-z).
    # z=lambda, lambda^2=(1+r^2)^2/(4r^2)=81/56.
    r=amps(2,[1,1]);r2=r[1];obj=(1+r2)**2/(4*r2)
    assert r==(1,Q(7,2)) and obj==Q(81,56)
    assert 1+r2-2*((1+r2)/2)+obj==obj
    exact_dual=prof(2,[1,1],[1,Q(25,56)],bits=120)
    # At optimal row1 w2/w1=(r2-1)/(2*sqrt(r2)).
    a,b=exact_dual["lower_ratio"]
    assert a*a<=obj<=b*b and b-a<Q(1,2**110)
    try:kern(1,Q(1,2),1,0)
    except ValueError:pass
    else:raise AssertionError("invalid ancestor geometry passed")
    print("cold #878 profiles",profiles,"kernel edge rows",rows,"pairs",pairs,
          "binary lower H=8/64/256",*(round(float(first[i]),9) for i in (8,64,256)),
          "two-level exact squared",obj)


if __name__=="__main__":main()
