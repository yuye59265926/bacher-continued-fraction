#!/usr/bin/env python3
"""Exact block messages checked against global conic support enumeration."""
import io
import json
import random
import runpy
import sys
from contextlib import redirect_stdout
from fractions import Fraction as F
from itertools import combinations
from os.path import dirname, join
from cactus_reversible_weights import analyze, Network, Infeasible


def direct_check(spec,out):
    assert out["feasible"]
    W=list(map(F,out["weights"]))
    P=[tuple(map(F,p)) for p in spec["points"]]
    I=set(range(len(P)))-set(spec["boundary"])
    assert len(W)==len(spec["edges"]) and all(w>0 for w in W)
    M=[[F(0)]*len(P[0]) for v in P]
    for (u,v),w in zip(spec["edges"],W):
        for j,q in enumerate(P[u]):
            a=w*(P[v][j]-q)
            M[u][j]+=a
            M[v][j]-=a
    assert all(not any(M[v]) for v in I)


def nonnegative_solution(full,columns,b):
    M=[[r[k] for k in columns]+[q] for r,q in zip(full,b)]
    n=len(columns)
    for j in range(n):
        k=next((k for k in range(j,len(M)) if M[k][j]),None)
        if k is None:
            return False
        M[k],M[j]=M[j],M[k]
        f=M[j][j]
        M[j]=[x/f for x in M[j]]
        for k in range(len(M)):
            if k!=j and M[k][j]:
                f=M[k][j]
                M[k]=[x-f*y for x,y in zip(M[k],M[j])]
    return all(M[i][-1]>=0 for i in range(n)) and all(not M[i][-1] for i in range(n,len(M)))


def brute_global(spec):
    # Homogeneity allows weights 1+y, y>=0. Any feasible cone representation
    # of -A*1 has independent support, by subtracting a signed dependence.
    P=[tuple(map(F,p)) for p in spec["points"]]
    I=sorted(set(range(len(P)))-set(spec["boundary"]))
    E=spec["edges"]
    A=[]
    for v in I:
        for j,p in enumerate(P[v]):
            A.append(tuple(P[b][j]-p if a==v else P[a][j]-p if b==v else F(0) for a,b in E))
    b=[-sum(a,F(0)) for a in A]
    return any(nonnegative_solution(A,S,b) for k in range(min(len(A),len(E))+1)
               for S in combinations(range(len(E)),k))


def with_leaf_balance(P,E,darts,no_leaf=()):
    P=list(P)
    n=len(P);B=[]
    for u in range(n):
        if u in no_leaf:
            continue
        s=[sum((F(w)*(P[v][j]-P[u][j]) for v,w in darts[u]),F(0))
           for j in range(len(P[u]))]
        B.append(len(P));P.append(tuple(a-b for a,b in zip(P[u],s)))
        E=E+[(u,B[-1])]
    return {"points":P,"edges":E,"boundary":B}


def triangle(rho=2,open_lower=None):
    E=[(0,1),(1,2),(2,0)]
    if open_lower is not None:
        P=[(0,0),(1,1),(-open_lower,1)]
        s=with_leaf_balance(P,E,[[],[(0,1),(2,1)],[(1,1),(0,1)]],(0,))
        n=len(s["points"])
        s["points"] += [(0,-1),(-1,-1)]
        s["boundary"] += [n,n+1]
        s["edges"] += [(0,n),(0,n+1)]
        return s
    P=[(1,0),(0,1),(-1,-1)]
    return with_leaf_balance(P,E,[[((v+1)%3,rho),((v-1)%3,1)] for v in range(3)])


def two_cycle_articulation():
    P=[(0,0),(1,1),(-1,1),(1,-1),(-1,-1)]
    E=[(0,1),(1,2),(2,0),(0,3),(3,4),(4,0)]
    darts=[[],[(0,2),(2,1)],[(1,1),(0,1)],[(0,2),(4,1)],[(3,1),(0,1)]]
    return with_leaf_balance(P,E,darts,(0,))


def rotation_cert(spec):
    P=spec["points"];I=set(range(len(P)))-set(spec["boundary"])
    J=[(-p[1],p[0]) if v in I else (0,0) for v,p in enumerate(P)]
    v=[sum((x-y)*(a-b) for x,y,a,b in zip(J[u],J[v],P[v],P[u]))
       for u,v in spec["edges"]]
    assert all(x<=0 for x in v) and any(x<0 for x in v)


def main():
    cases=0
    rng=random.Random(17421515)
    yes=no=0
    for t in range(60):
        P=[tuple(rng.randrange(-2,4) for _ in range(1+t%3)) for _ in range(2+t%4)]
        E=[]
        i=1
        while i<len(P):
            u=rng.randrange(i)
            if i+1<len(P) and rng.randrange(2):
                E.extend([(u,i),(i,i+1),(i+1,u)]);i+=2
            else:
                E.append((u,i));i+=1
        da=[[] for _ in P]
        for u,v in E:
            w=rng.randrange(1,5)
            da[u].append((v,w));da[v].append((u,w if t%3==0 else rng.randrange(1,5)))
        spec=with_leaf_balance(P,E,da)
        a=analyze(spec)
        b=brute_global(spec)
        assert a["feasible"]==b
        if b:
            yes+=1;direct_check(spec,a)
        else:
            no+=1
        if t%3==0:
            assert b
    print("global independent support enumeration:",yes,no)

    # Rotational negative witnesses in multiple lengths, using rational circle points.
    for n in range(4,11):
        # A sorted rational polygon starting with two antipodal-quadrant anchors.
        T=[F(-1),F(0),F(1)]
        T=sorted(set(T+[F(j,n) for j in range(1,n-3)]))
        P=[((1-t*t)/(1+t*t),2*t/(1+t*t)) for t in T]+[(-1,0)]
        k=len(P)
        for u in range(k):
            v=(u+1)%k
            p,q=P[u],P[v]
            assert p[0]*q[1]-p[1]*q[0]>0
        darts=[]
        for i in range(k):
            p,u,v=P[i],P[(i+1)%k],P[(i-1)%k]
            a=p[0]*u[1]-p[1]*u[0]
            b=p[0]*v[1]-p[1]*v[0]
            darts.append([((i+1)%k,1-b/a),((i-1)%k,1)])
        s=with_leaf_balance(P,[(i,(i+1)%k) for i in range(k)],darts)
        assert not analyze(s)["feasible"]
        rotation_cert(s)
        cases+=1
    print("rational planar rotation certificates:",cases)

    s=triangle()
    assert not analyze(s)["feasible"]
    z=analyze(dict(s,mode="unicyclic_margin"))
    assert z["infimum_power"]=="8" and z["power"]==3 and z["infimum_attained"]
    for low in (1,2,4):
        s=triangle(open_lower=low)
        assert not analyze(s)["feasible"]
        z=analyze(dict(s,mode="unicyclic_margin"))
        assert z["infimum_power"]==str(low) and not z["infimum_attained"]
    s=triangle(rho=1)
    direct_check(s,analyze(s))
    z=analyze(dict(s,mode="unicyclic_margin"))
    assert z["infimum_power"]=="1" and z["infimum_attained"]
    s=triangle(open_lower=F(1,2))
    direct_check(s,analyze(s))
    z=analyze(dict(s,mode="unicyclic_margin"))
    assert z["infimum_power"]=="1" and z["infimum_attained"]
    print("six cycle-margin exact controls (including nonattainment)")

    s=two_cycle_articulation()
    z=analyze(s)
    assert not z["feasible"] and z["empty_at"]==0 and not brute_global(s)
    assert [m["returned_ratio"] for m in z["cycle_messages"]]==[["2","2"],["2","2"]]
    T=Network(s)
    for ep,en in ((2,0),(5,3)):
        T.local(0,[(ep,en,(F(2),F(2)))])
    try:
        T.local(0,[(2,0,(F(2),F(2))),(5,3,(F(2),F(2)))])
    except Infeasible:
        pass
    else:
        raise AssertionError("individually feasible messages must collide")
    print("one shared-vertex coupling obstruction")

    for mode in (0,1):
        P=[tuple(rng.randrange(-3,5) for _ in range(6 if mode else 2)) for _ in range(33)]
        if mode:
            E=[(j,rng.randrange(j)) for j in range(1,len(P))]
        else:
            E=[e for j in range(16) for e in
               [(2*j,2*j+1),(2*j+1,2*j+2),(2*j+2,2*j)]]
        da=[[] for _ in P]
        for u,v in E:
            q=rng.randrange(1,7)
            da[u].append((v,q))
            da[v].append((u,rng.randrange(1,7) if mode else q))
        s=with_leaf_balance(P,E,da)
        a=analyze(s)
        direct_check(s,a)
        assert len(a["cycle_messages"])==(0 if mode else 16)
    print("16-cycle chain and six-dimensional tree controls")

    for bad in (
      {"points":[[i] for i in range(4)],"edges":[(0,1),(1,2),(2,0),(2,3),(3,1)],"boundary":[]},
      {"points":[[0],[1]],"edges":[(0,1),(1,0)],"boundary":[1]},
      {"points":[[0],[1,0]],"edges":[(0,1)],"boundary":[1]},
      {"points":[[0],[1]],"edges":[(0,1)],"boundary":[1],"mode":"unicyclic_margin"}):
        try:
            analyze(bad)
        except ValueError:
            pass
        else:
            raise AssertionError("bad input accepted")
    old=sys.argv[:]
    out=io.StringIO()
    try:
        sys.argv=["cactus_reversible_weights.py","--example"]
        with redirect_stdout(out):
            runpy.run_path(join(dirname(__file__),"cactus_reversible_weights.py"),run_name="__main__")
    finally:
        sys.argv=old
    s=json.loads(out.getvalue())
    direct_check(s,analyze(s))
    print("4 rejected inputs and CLI passed")


if __name__=="__main__":
    main()
