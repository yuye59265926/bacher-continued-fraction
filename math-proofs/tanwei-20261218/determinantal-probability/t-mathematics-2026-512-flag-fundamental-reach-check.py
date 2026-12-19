#!/usr/bin/env python3
"""Author replay: exhaustive basic interpolation and direct tree enumeration."""
from fractions import Fraction as F
from itertools import combinations
import io, json, random, runpy, sys
from os.path import dirname, join
from contextlib import redirect_stdout
from flag_seam_witness import analyze, cascade_test, graph_cascade, Stage, Span, dot


def det(A):
    if not A:
        return F(1)
    return sum(((-1)**j*F(v)*det([r[:j]+r[j+1:] for r in A[1:]])
                for j,v in enumerate(A[0]) if v),F(0))


def cramer(A,b):
    k=len(A)
    z=det(A)
    if not z:
        return None
    return tuple(det([r[:j]+[y]+r[j+1:] for r,y in zip(A,b)])/z
                 for j in range(k))


def exhaustive(q,mid,final):
    sub=[tuple(F(i==j) for i in range(q)) for j in range(q)]
    spans=[len(sub)]
    for L in mid:
        d=L["d"]
        split=len(sub[0]) if sub else q
        if not sub:
            spans.append(0)
            continue
        V=Span()
        found=[]
        for B in combinations(L["rows"],d):
            A=[list(r[split:]) for r in B]
            for x in sub:
                u=cramer(A,[-dot(r[:split],x) for r in B])
                if u is not None and V.add(x+u):
                    found.append(x+u)
        sub=found
        spans.append(len(sub))
    zero=True
    for x in sub:
        split=len(x)
        rows=final["rows"]
        d=final["d"]
        for B in combinations(rows,d):
            u=cramer([list(r[split:]) for r in B],[-dot(r[:split],x) for r in B])
            if u is not None:
                zero=zero and all(dot(r,x+u)==0 for r in rows)
                break
        else:
            raise AssertionError("invalid final stage")
    return zero,spans


def verify_numeric_witness(q,mid,final,witness):
    i=witness["start_coordinate"]
    z=tuple(F(j==i) for j in range(q))
    t=F(witness["positive_unselected_weight"])
    assert 0<t<=1
    for L,B in zip(mid,witness["selected_rows"]):
        d=L["d"]
        Z=L["rows"]
        assert len(B)==d and det([list(Z[i][len(z):]) for i in B])
        # Sum weighted outer products of complete stage rows, then split.
        M=[[sum((F(r[j])*F(r[k])*(1 if i in B else t)
                 for i,r in enumerate(Z)),F(0)) for k in range(len(z)+d)]
           for j in range(len(z),len(z)+d)]
        u=cramer([r[len(z):] for r in M],[-dot(r[:len(z)],z) for r in M])
        assert u is not None
        z=z+u
    return not compatible(z,final)


def compatible(z,final):
    rows=final["rows"]
    d=final["d"]
    for B in combinations(rows,d):
        u=cramer([list(r[len(z):]) for r in B],[-dot(r[:len(z)],z) for r in B])
        if u is not None:
            return all(dot(r,z+u)==0 for r in rows)
    raise AssertionError("no valid final basis")


def random_layer(rng,old,d,balanced):
    rows=[]
    for i in range(d):
        rows.append([rng.randint(-2,2) for _ in range(old)]+[int(i==j) for j in range(d)])
    for _ in range(rng.randrange(4)):
        c=[rng.randint(-1,1) for _ in range(d)]
        r=[sum(c[i]*rows[i][j] for i in range(d)) for j in range(old)]
        if not balanced:
            r=[x+rng.randint(-1,1) for x in r]
        rows.append(r+c)
    rng.shuffle(rows)
    return {"d":d,"rows":rows}


def tree_coeffs(n,groups,weights):
    edges=[(g,u,v,w) for g,(E,W) in enumerate(zip(groups,weights))
           for (u,v),w in zip(E,W)]
    def rank(es):
        p=list(range(n))
        def root(i):
            while p[i]!=i:
                i=p[i]
            return i
        k=0
        for g,u,v,w in es:
            a,b=root(u),root(v)
            if a!=b:
                p[a]=b
                k+=1
        return k
    cap=[rank([e for e in edges if e[0]<=j]) for j in range(len(groups))]
    count={}
    for T in combinations(edges,cap[-1]):
        if rank(T)!=cap[-1]:
            continue
        nums=[sum(1 for e in T if e[0]<=j) for j in range(len(groups)-1)]
        dy=tuple(r-k for r,k in zip(cap,nums))
        prod=F(1)
        for e in T:
            prod*=e[3]
        count[dy]=count.get(dy,F(0))+prod
    return count


def gamma_tree(n,groups,weights):
    d=len(groups)-1
    coef=tree_coeffs(n,groups,weights)
    base=coef[(0,)*d]
    P={(a,b):coef.get(tuple(int(a<=i<=b) for i in range(d)),F(0))/base
       for a in range(d) for b in range(a,d)}
    G={}
    for width in range(1,d+1):
        for a in range(d-width+1):
            b=a+width-1
            G[a,b]=P[a,b]-sum((G[a,h]*P[h+1,b] for h in range(a,b)),F(0))
    return G


def weights_for(groups,a,b,out):
    W=[[F(1)]*len(g) for g in groups]
    witness=out["witness"]
    t=F(witness["positive_unselected_weight"])
    for j,B in zip(range(a+1,b+1),witness["selected_rows"]):
        W[j]=[F(1) if i in B else t for i in range(len(groups[j]))]
    return W


def main():
    rng=random.Random(851219)
    yes,no=0,0
    for ii in range(105):
        q=rng.randrange(4)
        p=q
        stages=[]
        for jj in range(rng.randrange(4)):
            d=rng.randrange(4)
            stages.append(random_layer(rng,p,d,rng.randrange(3)==0))
            p+=d
        end=random_layer(rng,p,rng.randrange(4),ii%3==0)
        a=cascade_test(q,stages,end)
        z,r=exhaustive(q,stages,end)
        assert (a["identically_zero"],a["span_dimensions"])==(z,r)
        if z:
            no+=1
        else:
            yes+=1
            assert verify_numeric_witness(q,stages,end,a["witness"])
    assert yes and no
    print("exact exhaustive cascades:",yes,no)

    # Multi-exchange propagation along induced fundamental paths of requested length.
    for d in range(1,10):
        rows=[[0]+[int(i==j) for j in range(d)] for i in range(d)]
        rows += [[1]+[int(j==0) for j in range(d)]]
        rows += [[0]+[int(j in (i-1,i)) for j in range(d)] for i in range(1,d)]
        out=cascade_test(1,[{"d":d,"rows":rows}],{"d":0,"rows":[[0]*d+[1]]})
        assert out["span_dimensions"]==[1,d+1]
        assert all(i>=d for i in out["witness"]["selected_rows"][0])
    # Inactive isolated matroid component is not relaxed.
    out=cascade_test(1,[{"d":2,"rows":[[0,1,0],[0,0,1],[1,1,0]]}],
                     {"d":0,"rows":[[0,0,1]]})
    assert out["identically_zero"] and out["span_dimensions"]==[1,2]
    # Nonzero inherited voltage on an intermediate loop alone cannot activate a basis.
    out=cascade_test(1,[{"d":1,"rows":[[0,1],[1,0]]}],
                     {"d":0,"rows":[[0,1]]})
    assert out["identically_zero"] and out["span_dimensions"]==[1,1]
    print("path lengths, inactive component and intermediate loop: 11")

    # K4: structural/generic vs positive at the all-ones point.
    groups=[[(0,1)],[(0,2),(1,2),(0,3),(1,3)],[(2,3)]]
    raw={"graph":{"n":4,"groups":groups},"interval":[0,1]}
    out=analyze(raw)
    assert out["witness"]["positive_weight_trials"]==2
    assert gamma_tree(4,groups,[[1],[1,1,1,1],[1]])[0,1]==0
    assert gamma_tree(4,groups,[[1],[1,1,1,2],[1]])[0,1]==F(1,36)
    assert gamma_tree(4,groups,weights_for(groups,0,1,out))[0,1]>0

    all1=analyze({"graph":{"n":4,"groups":groups},"interval":"all"})
    assert all1["blend_trials"] and len(all1["positive_intervals"])==3
    assert all(z>0 for z in gamma_tree(4,groups,[[F(v) for v in w] for w in all1["edge_weights"]]).values())

    # Simple graph exposing the failure of one-basis-neighbor testing.
    groups=[[(0,1)],[(0,2)],[(0,3),(0,4),(2,3),(3,4)],[(1,4)]]
    raw2={"graph":{"n":5,"groups":groups},"interval":[1,2]}
    out=analyze(raw2)
    assert out["witness"]["selected_rows"]==[[2,3]]
    q,M,E=graph_cascade(5,groups,[1,2])
    L=Stage(q,M[0]["d"],M[0]["rows"])
    for B in combinations(range(len(L.D)),L.d):
        if len(set(B)-set(L.B))<=1 and det([list(L.D[i]) for i in B]):
            assert compatible(L.interpolate((F(1),),B),E)
    assert gamma_tree(5,groups,weights_for(groups,1,2,out))[1,2]>0

    gg=0
    multi=0
    for ii in range(16):
        n=rng.choice((4,5))
        groups=[[] for _ in range(rng.randrange(2,6))]
        for a,b in combinations(range(n),2):
            if b==a+1 or rng.randrange(3):
                groups[rng.randrange(len(groups))].append((a,b))
        W=[[F(rng.randint(1,5),rng.randint(1,5)) for _ in g] for g in groups]
        G=gamma_tree(n,groups,W)
        both=analyze({"graph":{"n":n,"groups":groups},"interval":"all"})
        G2=gamma_tree(n,groups,[[F(v) for v in w] for w in both["edge_weights"]])
        assert sorted(tuple(I) for I in both["positive_intervals"])==sorted(I for I in G2 if G2[I]>0)
        assert sorted(tuple(I) for I in both["identically_zero_intervals"])==sorted(I for I in G2 if G2[I]==0)
        multi+=1
        for a,b in G:
            raw={"graph":{"n":n,"groups":groups},"interval":[a,b]}
            ans=analyze(raw)
            if ans["identically_zero"]:
                assert G[a,b]==0
            else:
                assert gamma_tree(n,groups,weights_for(groups,a,b,ans))[a,b]>0
            gg+=1
    print("simple graph interval tree enumeration:",gg+2,"and simultaneous weights:",multi+1)

    rejects=[
        {"start_dim":1,"middle":[],"final":{"d":1,"rows":[[0,0]]}},
        {"start_dim":1,"middle":[],"final":{"d":1,"rows":[[1]]}},
        {"start_dim":1,"middle":[],"final":{"d":0,"rows":[[0.5]]}},
        {"graph":{"n":2,"groups":[[(0,0)],[(0,1)]]},"interval":[0,0]},
    ]
    for raw in rejects:
        try:
            analyze(raw)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid input accepted")
    original=sys.stdin
    out=io.StringIO()
    try:
        sys.stdin=io.StringIO(json.dumps(raw2))
        with redirect_stdout(out):
            runpy.run_path(join(dirname(__file__),"flag_seam_witness.py"),run_name="__main__")
    finally:
        sys.stdin=original
    assert json.loads(out.getvalue())["witness"]["selected_rows"]==[[2,3]]
    print("4 rejected input cases and CLI passed")


if __name__=="__main__":
    main()
