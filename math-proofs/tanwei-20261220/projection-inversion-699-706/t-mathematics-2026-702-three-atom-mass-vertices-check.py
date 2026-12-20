"""Author exact replay of #702/A225."""
from fractions import Fraction as Q
try:
    import t_tool_2026_three_atom_mass_vertices as T
except ModuleNotFoundError:
    from importlib.util import spec_from_file_location,module_from_spec
    from pathlib import Path
    spec=spec_from_file_location("t_tool_2026_three_atom_mass_vertices",
        Path(__file__).with_name("t-tool-2026-three-atom-mass-vertices.py"))
    T=module_from_spec(spec)
    spec.loader.exec_module(T)

def graph_components(U):
    parent=list(range(6))
    def root(i):
        while parent[i]!=i:
            i=parent[i]
        return i
    for i in range(3):
        for j in range(3):
            if U[i][j]:
                a,b=root(i),root(3+j)
                assert a!=b # a positive-only cycle would contradict tree uniqueness
                parent[a]=b
    return [[i for i in range(6) if root(i)==r] for r in sorted({root(j) for j in range(6)})]

def rank(A,n):
    A=[list(map(Q,row)) for row in A]
    r=0
    for j in range(n):
        i=next((i for i in range(r,len(A)) if A[i][j]),None)
        if i is None:
            continue
        A[r],A[i]=A[i],A[r]
        for i in range(r+1,len(A)):
            if A[i][j]:
                w=A[i][j]/A[r][j]
                A[i]=[x-w*y for x,y in zip(A[i],A[r])]
        r+=1
    return r

def main():
    C,V=T.catalogue()
    assert len(T.arrangement())==24 and len(V)==58 and len(C)==6
    expected=[
      ((0,0,1),(0,0,1)),
      ((0,Q(1,3),Q(2,3)),(Q(1,3),)*3),
      ((0,Q(1,2),Q(1,2)),(0,Q(1,2),Q(1,2))),
      ((Q(1,5),Q(1,5),Q(3,5)),(Q(1,5),Q(2,5),Q(2,5))),
      ((Q(1,4),Q(1,4),Q(1,2)),(Q(1,4),Q(1,4),Q(1,2))),
      ((Q(1,3),)*3,(Q(1,3),)*3)]
    assert set(C)=={T.types(a,b) for a,b in expected}
    realization=blocks=duals=0
    for Vtx,labels in V.items():
        a,b=T.mass(Vtx)
        P,R,G=T.realization(a,b,labels)
        spans=[(1,1,1,0,0,0),(0,0,0,1,1,1)]
        for k in range(len(G)):
            U=G[k]
            assert tuple(sum(row) for row in U)==a
            assert tuple(sum(row[j] for row in U) for j in range(3))==b
            assert len({x[k] for x in P})==len({y[k] for y in R})==3
            for K in graph_components(U):
                spans.append(tuple((1 if i<3 else -1) if i in K else 0 for i in range(6)))
            blocks+=1
        assert rank(spans,6)==6
        realization+=1
    target_a=(Q(3,5),Q(1,5),Q(1,5));target_b=(Q(2,5),Q(2,5),Q(1,5))
    assert T.squared_coordinate_cost(target_a,target_b)==Q(6,5)
    assert T.fifth_dual(target_a,target_b)==Q(8,5)
    for a,b in T.counting_layers(4):
        assert T.squared_coordinate_cost(a,b)>=T.fifth_dual(a,b)
        duals+=1
    assert duals==370
    layers=[
        (Q(3,10),(Q(2,3),0,Q(1,3)),(Q(2,3),Q(1,3),0)),
        (Q(3,10),(Q(2,3),Q(1,3),0),(Q(1,3),)*3),
        (Q(2,5),(Q(1,2),Q(1,4),Q(1,4)),(Q(1,4),Q(1,2),Q(1,4)))]
    assert sum(w for w,a,b in layers)==1
    assert tuple(sum(w*a[i] for w,a,b in layers) for i in range(3))==target_a
    assert tuple(sum(w*b[i] for w,a,b in layers) for i in range(3))==target_b
    assert all(T.squared_coordinate_cost(a,b)==T.fifth_dual(a,b) for w,a,b in layers)
    assert sum(w*T.squared_coordinate_cost(a,b) for w,a,b in layers)==Q(8,5)
    print(f"ordered real vertex realizations={realization}; exact transport-forest blocks={blocks}; "
          f"counting-layer exact dual checks={duals}; sharp cost gap={Q(2,5)}")
if __name__=="__main__":
    main()
