#!/usr/bin/env python3
"""Exact replay for the two-seam cancellation theorem and the order tool."""
import io
import json
import random
import runpy
import sys
from contextlib import redirect_stdout
from fractions import Fraction as F
from itertools import combinations, product
from os.path import dirname, join
from dirichlet_order_witness import analyze


def harmonic(n,E,W,low=0,high=1):
    I=[i for i in range(n) if i not in (low,high)]
    V={v:i for i,v in enumerate(I)}
    d=len(I)
    M=[[F(0)]*(d+1) for _ in I]
    for (u,v),w in zip(E,W):
        assert w>0
        for a,b in ((u,v),(v,u)):
            if a in V:
                M[V[a]][V[a]]+=w
                if b in V:
                    M[V[a]][V[b]]-=w
                elif b==high:
                    M[V[a]][-1]+=w
    for j in range(d):
        v=next(i for i in range(j,d) if M[i][j])
        M[v],M[j]=M[j],M[v]
        z=M[j][j]
        M[j]=[a/z for a in M[j]]
        for i in range(j+1,d):
            if M[i][j]:
                z=M[i][j]
                M[i]=[a-z*b for a,b in zip(M[i],M[j])]
    x=[F(0)]*d
    for j in reversed(range(d)):
        x[j]=M[j][-1]-sum((M[j][k]*x[k] for k in range(j+1,d)),F(0))
    return tuple(F(0) if i==low else F(1) if i==high else x[V[i]] for i in range(n))


def zero_residual(n,E,W,h,low=0,high=1):
    r=[F(0)]*n
    for (u,v),w in zip(E,W):
        r[u]+=w*(h[u]-h[v])
        r[v]-=w*(h[u]-h[v])
    return not any(r[i] for i in range(n) if i not in (low,high))


def reduces(n,edges,signs=None):
    """Build problem, or with a valid coloring build bounded integer witness."""
    deg=[0]*n
    for e in edges:
        for v in e:
            deg[v]+=1
    H=[F(0),F(1),F(1,2)]
    E=[]
    W=[]
    last=[]
    def vert(z):
        H.append(F(z))
        return len(H)-1
    def edge(u,v,w):
        E.append((u,v))
        W.append(w)
    edge(0,2,2);edge(1,2,2)
    X=[vert(F(3 if signs and signs[v] else 1,4)) for v in range(n)]
    for i,x in enumerate(X):
        for _ in range(max(1,deg[i])):
            for b in (0,1):
                k=vert((b+H[x])/2)
                z=(12 if not deg[i] else 32) if int(H[x]>F(1,2))==b else 4
                edge(b,k,z);edge(k,x,z)
    for C in edges:
        p=sum(bool(signs and signs[i]) for i in C)
        q=len(C)-p
        if signs is not None and (not p or not q):
            raise ValueError("monochromatic hyperedge")
        for b in (0,1):
            c=vert(F(1,2))
            tw=(4*p-q if b==0 else 4*q-p) if signs is not None else 2
            edge(b,c,tw)
            last.append((2,c))
            for i in C:
                edge(X[i],c,8 if int(H[X[i]]>F(1,2))!=b else 2)
    assert all(u!=v for u,v in E+last+[(0,1)])
    assert len(set(tuple(sorted(e)) for e in E+last+[(0,1)]))==len(E)+len(last)+1
    if signs is not None:
        assert set(W)<={2,3,4,7,8,12,32}
        assert zero_residual(len(H),E,W,H)
    return len(H),E,last,W,tuple(H),X


def coloring(n,edges):
    return next((bits for bits in product((0,1),repeat=n)
                 if all({bits[v] for v in e}=={0,1} for e in edges)),None)


def gamma_formula(h,last):
    return sum(((h[u]-h[v])**2 for u,v in last),F(0))


def subdivide_bipartite(n,E,last):
    # Terminals must be opposite; the final star's center must oppose each mate.
    C=[0]*n
    C[1]=1
    C[2]=1
    paths=[]
    out=[]
    for u,v in E:
        L=2 if C[u]==C[v] else 3
        Z=[u]
        for j in range(1,L):
            Z.append(len(C));C.append(C[u]^(j&1))
        Z.append(v)
        paths.append(list(range(len(out),len(out)+L)))
        out.extend(zip(Z,Z[1:]))
    assert all(C[u]!=C[v] for u,v in out+last+[(0,1)])
    return len(C),out,paths


def effective(W,paths):
    return [1/sum((1/F(W[j]) for j in P),F(0)) for P in paths]


def gamma_trees(n,groups,weights):
    """Independent normalized formal log coefficient by spanning tree enumeration."""
    E=[(j,u,v,F(w)) for j,(group,W) in enumerate(zip(groups,weights))
       for (u,v),w in zip(group,W)]
    def rank(es):
        comp=list(range(n))
        r=0
        for _,u,v,_ in es:
            p,q=comp[u],comp[v]
            if p!=q:
                r+=1
                comp=[p if c==q else c for c in comp]
        return r
    R=[rank([e for e in E if e[0]<=j]) for j in (0,1)]
    C={}
    for T in combinations(E,n-1):
        if rank(T)!=n-1:
            continue
        a=tuple(R[j]-sum(1 for e in T if e[0]<=j) for j in (0,1))
        w=F(1)
        for e in T:
            w*=e[3]
        C[a]=C.get(a,F(0))+w
    f=C[(0,0)]
    return C.get((1,1),0)/f-C.get((1,0),0)*C.get((0,1),0)/(f*f)


def main():
    rng=random.Random(1951219)
    valid=0
    for _ in range(55):
        n=rng.randrange(2,11)
        E=[(u,v) for u,v in combinations(range(n),2)
           if v==u+1 or rng.randrange(3)==0]
        W=[F(rng.randrange(1,15),rng.randrange(1,10)) for _ in E]
        h=harmonic(n,E,W)
        for preserve in (False,True):
            ans=analyze({"n":n,"edges":E,"low":0,"high":1,
                         "levels":list(map(str,h)),"preserve_values":preserve})
            assert ans["feasible"]
            vv=tuple(map(F,ans["potentials"]))
            T=tuple(map(F,ans["weights"]))
            assert harmonic(n,E,T)==vv
            assert all(((a>b)-(a<b))==((c>d)-(c<d))
                       for a,c in zip(h,vv) for b,d in zip(h,vv))
            if not preserve:
                assert max(T)<=len(E)*(n-1) and min(T)>=1
            valid+=1
    flat=analyze({"n":5,"edges":[[0,1],[0,2],[2,3],[3,1],[2,4]],
                  "low":0,"high":1,"levels":[0,3,1,2,1]})
    assert flat["feasible"]
    high=analyze({"n":4,"edges":[[0,2],[2,3],[3,1]],
                  "low":0,"high":1,"levels":[0,3,2,1]})
    assert high["feasible"]==False and high["vertex"]==2
    print("constructive order replay:",valid,"plus plateau and strict-local-obstruction")

    yes=0
    bip=0
    forms=[[(0,1,2)],[(0,1)],[(0,1,2),(0,2,3)]]
    for _ in range(72):
        n=rng.randrange(3,8)
        s=[rng.randrange(2) for _ in range(n)]
        Fcs=[T for k in (2,3) for T in combinations(range(n),k)
             if len({s[v] for v in T})==2]
        if Fcs:
            forms.append(rng.sample(Fcs,rng.randrange(1,min(8,len(Fcs))+1)))
    for C in forms:
        n=1+max(max(e) for e in C)
        s=coloring(n,C)
        assert s is not None
        m,E,last,W,h,X=reduces(n,C,s)
        assert gamma_formula(h,last)==0
        if yes<12:
            assert harmonic(m,E,W)==h
        assert all(2<=w<=32 for w in W)
        if yes<12:
            k,out,P=subdivide_bipartite(m,E,last)
            U=[len(p)*w for p,w in zip(P,W) for _ in p]
            assert all(4<=x<=96 for x in U) and effective(U,P)==W
            if yes==0:
                assert harmonic(k,out,U)[:m]==h
            bip+=1
        yes+=1
    print("colorable instances with bounded positive integer certificates:",yes)

    fano=[(0,1,2),(0,3,4),(0,5,6),(1,3,5),(1,4,6),(2,3,6),(2,4,5)]
    no_sets=[[(0,)],[(0,1),(1,2),(0,2)],list(combinations(range(5),3)),fano]
    no=0
    epsilon_count=0
    for C in no_sets:
        n=1+max(max(e) for e in C)
        assert coloring(n,C) is None
        m,E,last,_,_,X=reduces(n,C)
        observed={v for _,v in last}
        k,out,P=subdivide_bipartite(m,E,last)
        for _ in range(7):
            W=[rng.randrange(2,33) for _ in E]
            h=harmonic(m,E,W)
            col=[int(h[v]>h[2]) for v in X]
            assert any(len({col[i] for i in e})==1 for e in C)
            assert gamma_formula(h,last)>=F(1,833**2)
            no+=1
            U=[rng.randrange(4,97) for _ in out]
            r=harmonic(m,E,effective(U,P))
            assert gamma_formula(r,last)>=F(1,4033**2)
            bip+=1
        for t in (F(1),F(1,10),F(1,100),F(1,1000)):
            W=[t if ((u in (0,1)) and (v in observed)) else F(1) for u,v in E]
            h=harmonic(m,E,W)
            g=gamma_formula(h,last)
            # Symmetric arms yield x_v=1/2; c0,c1 have deviations +/- t/(2(|C|+t)).
            assert g==sum((2*(t/(2*(len(e)+t)))**2 for e in C),F(0))
            assert g>0
            epsilon_count+=1
    print("no instances gap tests and positive vanishing-infimum family:",no,epsilon_count)
    print("whole-graph bipartite positive witnesses and no-gap tests:",bip)

    gg=0
    for _ in range(24):
        # Six vertices, connected middle, terminals 0,1 present only in the first group
        # as a paired edge. Last observes the two previously nonadjacent mates of h.
        mid=[(0,2),(1,2),(0,3),(1,3),(0,4),(1,4),(3,5),(4,5)]
        last=[(2,3),(2,4)]
        W=[rng.randrange(1,9) for _ in mid]
        h=harmonic(6,mid,W)
        assert gamma_trees(6,[[(0,1)],mid,last],[[1],W,[1,1]])==gamma_formula(h,last)
        gg+=1
    print("independent tree-enumeration identities:",gg)

    for raw in (
            {"n":3,"edges":[[0,1]],"low":0,"high":1,"levels":[0,2,1]},
            {"n":3,"edges":[[0,1],[1,0],[0,2]],"low":0,"high":1,"levels":[0,2,1]},
            {"n":2,"edges":[],"low":0,"high":1,"levels":[0,0]},
            {"n":2,"edges":[[0,1]],"low":0,"high":1,"levels":[0,0.5]}):
        try:
            analyze(raw)
        except ValueError:
            pass
        else:
            raise AssertionError("accepted invalid input")
    old=sys.argv[:]
    out=io.StringIO()
    try:
        sys.argv=["dirichlet_order_witness.py","--example"]
        with redirect_stdout(out):
            runpy.run_path(join(dirname(__file__),"dirichlet_order_witness.py"),run_name="__main__")
    finally:
        sys.argv=old
    assert analyze(json.loads(out.getvalue()))["feasible"]
    print("4 invalid inputs and CLI passed")


if __name__=="__main__":
    main()
