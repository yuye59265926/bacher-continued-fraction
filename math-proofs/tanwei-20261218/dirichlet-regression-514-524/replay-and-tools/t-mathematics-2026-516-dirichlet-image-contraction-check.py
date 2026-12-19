#!/usr/bin/env python3
"""Independent signed-tree, nonconvexity and mixture-amplification checks."""
from fractions import Fraction as F
from itertools import combinations
from os.path import dirname, join
from contextlib import redirect_stdout
import io, json, random, runpy, sys
from dirichlet_mixture_bounds import analyze, Graph


def rooted_tree_currents(spec,W,v):
    E=[tuple(x) for x in spec["edges"]]
    B=set(map(int,spec["boundary"]))
    root=min(B)
    I={x for x in range(spec["n"]) if x not in B}
    G=[(root if u in B else u,root if w in B else w) for u,w in E]
    count=F(0);out=[F(0)]*len(G)
    for T in combinations(range(len(G)),len(I)):
        A={i:[] for i in I|{root}}
        weight=F(1)
        for e in T:
            u,z=G[e]
            A[u].append((z,e,1));A[z].append((u,e,-1))
            weight*=W[e]
        if not weight:
            continue
        seen={v:None}
        todo=[v]
        for u in todo:
            for q,e,t in A[u]:
                if q not in seen:
                    seen[q]=(u,e,t)
                    todo.append(q)
        if len(todo)!=len(I)+1:
            continue
        count+=weight
        y=root
        while y!=v:
            y,j,sgn=seen[y]
            out[j]+=weight*sgn
    return tuple(w/count for w in out)


def main():
    rng=random.Random(1748516)
    ident=0
    for z in range(80):
        n=rng.randrange(3,10)
        d=1+z%3
        E=[(u,v) for u,v in combinations(range(n),2)
           if v==u+1 or rng.randrange(5)==0]
        B={str(0):[0]*d,str(n-1):[rng.randrange(-4,5) for _ in range(d)]}
        W=[[F(rng.randrange(1,7) if v==u+1 else rng.randrange(6),rng.randrange(1,5))
            for u,v in E] for _ in range(1+z%4)]
        r={"n":n,"edges":E,"boundary":B,"weights":[list(map(str,w)) for w in W],
           "mix":[rng.randrange(1,8) for _ in W],"include_currents":True}
        if z%2==0:
            r["reference"]=[B[str(v)] if str(v) in B else [rng.randrange(-4,5) for _ in range(d)]
                            for v in range(n)]
        out=analyze(r)
        assert F(out["observed_distance"])<=max(map(F,out["green_bounds"].values()),default=0)
        if n<=6:
            w=list(map(F,out["mixed_weights"]))
            for v,c in out["green_currents"].items():
                assert tuple(map(F,c))==rooted_tree_currents(r,w,int(v))
                ident+=1
    print("random mixtures:",80,"signed rooted-tree rows:",ident)

    # Distinct positive-support graphs, all still Dirichlet-admissible.
    r={"n":4,"edges":[[0,2],[2,3],[3,1]],"boundary":{"0":[0],"1":[1]},
       "weights":[[2,0,1],[0,2,3]],"include_currents":True}
    o=analyze(r)
    assert tuple(map(F,o["mixed_weights"]))==(F(1),F(1),F(2))
    assert tuple(map(F,o["positions"][2]))==(F(2,5),)

    # Whole independent box [1,2] on K_{2,3}; midpoint not in ANY strict positive image.
    r={"n":5,"edges":[[0,2],[0,4],[1,2],[1,4],[2,3],[3,4]],
       "boundary":{"0":[0],"1":[1]},"weights":[[2,2,1,2,2,1],[1,2,2,2,1,1]]}
    G=Graph(r)
    a,b=[G.solve(list(map(F,w))) for w in r["weights"]]
    p=[(u[0]+v[0])/2 for u,v in zip(a,b)]
    assert p[2:]==[F(779,1550),F(76,155),F(386,775)]
    assert p[3]<min(p[2],p[4])
    print("nonconvex strict and full-box images verified")

    # Fixed [1,4] ratio domain; averaging conductance amplifies a small error linearly.
    for m in (1,2,4,8,16):
        n=4*m+1
        W0=[1,4]*m+[F(8,5)]*(2*m)
        W1=[4,1]*m+[F(8,5)]*(2*m)
        r={"n":n,"edges":[[v,v+1] for v in range(n-1)],
           "boundary":{"0":[0],str(n-1):[1]},
           "weights":[list(map(str,w)) for w in (W0,W1)]}
        o=analyze(r)
        assert F(o["positions"][2*m][0])==F(16,41)
        assert F(o["sample_distances"][1])==F(3,10*m)
        assert F(o["observed_distance"])>=F(9,82)
        assert F(o["observed_distance"])/F(o["sample_distances"][1])>=F(15*m,41)
    print("five sharp-order paths with weights in [1,4]")

    # Verify chart truncation and basic input rejects.
    r={"n":4,"edges":[[0,2],[2,3],[3,1]],"boundary":{"0":[0],"1":[1]},
       "weights":[[1,1,1],[10,1,10]]}
    a=analyze(dict(r,radius="1/100"))
    assert a["mix"]==["1","0"] and a["observed_distance"]=="0"
    b=analyze(dict(r,radius="1"))
    assert all(F(x)>0 for x in b["mix"])
    for raw in (dict(r,weights=[[0,1,0]]),dict(r,weights=[[1,-1,1]]),
                dict(r,radius="0"),dict(r,mix=[0,0])):
        try:
            analyze(raw)
        except ValueError:
            pass
        else:
            raise AssertionError("bad data accepted")
    old=sys.argv[:];s=io.StringIO()
    try:
        sys.argv=["dirichlet_mixture_bounds.py","--example"]
        with redirect_stdout(s):
            runpy.run_path(join(dirname(__file__),"dirichlet_mixture_bounds.py"),run_name="__main__")
    finally:
        sys.argv=old
    assert F(analyze(json.loads(s.getvalue()))["uniform_bound"])>0
    print("two patch controls, four rejections and CLI passed")


if __name__=="__main__":
    main()
