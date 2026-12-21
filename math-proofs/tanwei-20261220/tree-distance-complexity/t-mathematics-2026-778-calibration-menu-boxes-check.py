"""Author replay for A301. Standard library, reads the adjacent A301 only."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import random
import runpy

if "BoxMenus" not in globals():
    api=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-calibration-menu-boxes.py")))
    BoxMenus=api["BoxMenus"]
    clique_instance=api["clique_instance"]


def original_truth(data,x):
    # Independent closure via the observed distance inequalities only.
    H,boxes,b=data
    if any(not a<=t<=c for t,(a,c) in zip(x,boxes)):
        return False
    h=[a+(0 if g is None else x[g]) for a,g in H]
    if min(h)<0:
        return False
    adj=[[] for _ in H]; lower=[]
    for (i,j),(l,u) in b.items():
        if u is not None:
            if abs(h[i]-h[j])>u:
                return False
            w=(h[i]+h[j]-u)/2
            adj[i].append((j,w)); adj[j].append((i,w))
        if l:
            if h[i]+h[j]<l:
                return False
            lower.append((i,j,(h[i]+h[j]-l)/2))
    for i,j,q in lower:
        seen={i}; todo=[i]
        while todo:
            v=todo.pop()
            for w,a in adj[v]:
                if w not in seen and a>q:
                    seen.add(w); todo.append(w)
        if j in seen:
            return False
    return True


def physical_tree(data,x):
    # Independent Kruskal construction on original upper data.
    H,boxes,b=data
    h=[F(a)+(0 if g is None else x[g]) for a,g in H]; n=len(h)
    p=list(range(n))
    def r(i):
        return i if p[i]==i else r(p[i])
    top=list(range(n)); depth=h+[F(0)]
    edges=[]
    for w,i,j in sorted((((h[i]+h[j]-u)/2,i,j) for (i,j),(l,u) in b.items()
                         if u is not None),reverse=True):
        a,b0=r(i),r(j)
        if a!=b0 and w>0:
            v=len(depth)
            depth.append(w)
            edges.extend((v,top[k],depth[top[k]]-w) for k in (a,b0))
            p[b0]=a; top[a]=v
    for i in range(n):
        if p[i]==i:
            edges.append((n,top[i],depth[top[i]]))
    adj=[[] for _ in depth]
    for i,j,w in edges:
        assert w>=0
        adj[i].append((j,w));adj[j].append((i,w))
    def row(s):
        out={s:F(0)}; stack=[s]
        while stack:
            v=stack.pop()
            for w,a in adj[v]:
                if w not in out:
                    out[w]=out[v]+a;stack.append(w)
        assert len(out)==len(depth)
        return out
    rows=[row(i) for i in range(n+1)]
    d=tuple(tuple(row_i[j] for j in range(n+1)) for row_i in rows)
    for i in range(n):
        assert d[i][n]==h[i]
    for (i,j),(l,u) in b.items():
        assert l<=d[i][j] and (u is None or d[i][j]<=u)
    return d


def main():
    A=BoxMenus([(0,1),(2,3)],[(0,2),(1,3)])
    assert tuple(A.projected_components())==(
        ((0,2),((F(60),F(68)),(F(4412),F(4420)))),
        ((1,3),((F(2172),F(2180)),(F(6780),F(6788)))))
    x=(F(64),F(4416)); data=A.data()
    D=physical_tree(data,x)
    for i,j in combinations(range(len(D)),2):
        assert D[i][j]>=A.B and D[i][j]==A.distance(x,i,j)
    d=len(A.b)
    assert d%4==0
    try:
        list(A.projected_components(limit=1))
        raise AssertionError("expected explicit enumeration cap")
    except RuntimeError:
        pass

    for M in range(1,28):
        C=BoxMenus([range(M)],[])
        vv=list(C.code.values())
        diffs=[a-b for a in vv for b in vv if a!=b]
        assert len(set(diffs))==M*(M-1)
    rng=random.Random(778)
    probes=witnesses=0
    classes=((0,1),(2,3),(4,))
    E=[(a,b) for i,j in combinations(range(3),2) for a in classes[i] for b in classes[j]]
    for bits in product((0,1),repeat=len(E)):
        good={frozenset(e) for a,e in zip(bits,E) if a}
        A=BoxMenus(classes,[e for a,e in zip(bits,E) if a])
        expect=[v for v in product(*classes)
                if all(frozenset(p) in good for p in combinations(v,2))]
        Dlt={p:F(rng.randrange(-4,5),4) for p in A.b}
        # Includes unequal perturbations on the two cancellation edges
        # and the middle edge exactly at the allowed perturbation extremes.
        data=A.data(Dlt)
        comps=list(A.projected_components(Dlt))
        assert [v for v,box in comps]==expect
        bands=A.bands(Dlt)
        points=[]
        for g in range(3):
            vv=set()
            for a,b in bands[g].values():
                assert a<b
                vv.update((a,b,(a+b)/2))
                for t in (a-F(1,7),b+F(1,7)):
                    if A.boxes[g][0]<=t<=A.boxes[g][1]:
                        vv.add(t)
            points.append(tuple(sorted(vv)))
        for x in product(*points):
            by_boxes=any(all(a<=v<=b for v,(a,b) in zip(x,box)) for _,box in comps)
            assert by_boxes==original_truth(data,x)==A.physical_test(x,Dlt)
            probes+=1
        chosen=next(iter(expect),None)
        if chosen and witnesses<15:
            x=tuple(F(A.code[g]) for g in chosen)
            W=physical_tree(data,x)
            assert all(W[i][j]==A.distance(x,i,j,Dlt) for i,j in combinations(range(len(W)),2))
            witnesses+=1
        for v in product(*classes):
            mid=tuple(F(A.code[a]) for a in v)
            assert original_truth(data,mid)==(v in expect)

    counts=0
    for repeat in range(40):
        n=4+(repeat%4); k=1+(repeat%min(4,n))
        edges=[e for e in combinations(range(n),2) if rng.randrange(3)]
        E=set(edges)
        cliques=[C for C in combinations(range(n),k) if all(e in E for e in combinations(C,2))]
        A=clique_instance(n,k,edges)
        c=list(A.projected_components())
        assert [tuple(v for i,v in seq) for seq,_ in c]==cliques
        assert all(len(bounds)==k and all(b-a==8 for a,b in bounds) for _,bounds in c)
        counts+=len(c)
    print(f"PASS: 256 all cross-edge menus, {probes} original-data rational points, "
          f"{witnesses+1} independent physical tree certificates; 40 parsimonious "
          f"clique instances ({counts} box components counted).")


if __name__=="__main__":
    main()
