"""Author replay #758; adjacent t-tool-2026-tree-return-jets.py."""
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations_with_replacement
from pathlib import Path
from random import Random
from sys import modules

if "a281" in modules:
    T=modules["a281"]
else:
    s=spec_from_file_location("a281",Path(__file__).with_name("t-tool-2026-tree-return-jets.py"))
    T=module_from_spec(s)
    modules["a281"]=T
    s.loader.exec_module(T)


def dense(n,E,W,K,m=None,adj=False):
    m=[F(1)]*n if m is None else m
    A=[[F(0)]*n for _ in range(n)]
    deg=[0]*n
    for (a,b),w in zip(E,W):
        deg[a]+=1
        deg[b]+=1
        A[a][b]+=w/m[a]
        A[b][a]+=w/m[b]
        if not adj:
            A[a][a]-=w/m[a]
            A[b][b]-=w/m[b]
    D={}
    for i in range(n):
        if deg[i]!=1:
            continue
        z=[F(j==i) for j in range(n)]
        vals=[z[i]]
        for k in range(K):
            z=[sum(a*b for a,b in zip(row,z)) for row in A]
            vals.append(z[i])
        D[i]=tuple(vals)
    return D


def spiders():
    ct=0
    for h in range(2,5):
        for a in combinations_with_replacement(range(1,5),h):
            n,E,w,v=T.spider_witness(a)
            assert w!=v
            for adj in (False,True):
                K=T.spider_order(a,adj)
                assert T.peeling_order(n,E,adj)[0]==K
                W=T.leaf_jets(n,E,w,K,adjacency=adj)
                V=T.leaf_jets(n,E,v,K,adjacency=adj)
                assert W!=V
                assert {i:s[:-1] for i,s in W.items()}=={i:s[:-1] for i,s in V.items()}
                exp=tuple(q*q for q in w) if adj else w
                assert T.recover(n,E,W,adjacency=adj)==exp
            ct+=1
    assert T.spider_order((1,12,12))==23
    return ct


def arbitrary():
    rng=Random(723)
    for n in range(2,15):
        for repeat in range(3):
            E=[(rng.randrange(j),j) for j in range(1,n)]
            rng.shuffle(E)
            w=tuple(F(rng.randrange(1,10),rng.randrange(1,5)) for _ in E)
            m=tuple(F(rng.randrange(1,10),rng.randrange(1,5)) for _ in range(n))
            K,_=T.peeling_order(n,E)
            G=dense(n,E,w,K,m)
            assert G==T.leaf_jets(n,E,w,K,m)
            assert T.recover(n,E,G,masses=m)==w
            J,_=T.peeling_order(n,E,adjacency=True)
            U=dense(n,E,w,J,adj=True)
            assert U==T.leaf_jets(n,E,w,J,adjacency=True)
            assert T.recover(n,E,U,adjacency=True)==tuple(v*v for v in w)
    n,E=T.spider((1,2,3))
    K=T.peeling_order(n,E)[0]+2
    G=T.leaf_jets(n,E,[1]*len(E),K)
    v=min(G)
    G[v]=G[v][:-1]+(G[v][-1]+1,)
    try:
        T.recover(n,E,G)
    except ValueError:
        pass
    else:
        raise AssertionError("changed moment was not rejected")
    return 39


if __name__=="__main__":
    print("PASS both sharp spider thresholds and collision controls:",spiders())
    print("PASS independent dense derivatives, masses, arbitrary trees and bad data:",arbitrary())
