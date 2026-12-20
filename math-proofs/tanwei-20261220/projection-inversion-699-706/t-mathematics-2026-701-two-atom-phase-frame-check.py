"""Author replay #701/A224, entirely Fraction."""
from fractions import Fraction as Q
from itertools import combinations,product
from random import Random
try:
    import t_tool_2026_two_atom_phase_frame as T
except ModuleNotFoundError:
    from importlib.util import spec_from_file_location,module_from_spec
    from pathlib import Path
    spec=spec_from_file_location("t_tool_2026_two_atom_phase_frame",
        Path(__file__).with_name("t-tool-2026-two-atom-phase-frame.py"))
    T=module_from_spec(spec)
    spec.loader.exec_module(T)
A=((1,0,0),(0,1,0),(0,0,1),(1,1,1),(1,2,3))

def main():
    blocks=frame=pairs=collisions=partitions=0
    rng=Random(701)
    for a,b in product((Q(i,19) for i in range(20)),repeat=2):
        G,m=T.forced_block(a,b)
        assert m==2*min(a,1-a,b,1-b)
        lo,hi=max(Q(0),a+b-1),min(a,b)
        for u in (lo,hi,(lo+hi)/2):
            w=(u,a-u,b-u,1-a-b+u)
            v=[x-y for x,y in zip(w,G)]
            assert min(v)>=0 and [sum(v[:2]),sum(v[2:]),v[0]+v[2],v[1]+v[3]]==[m/2]*4
        blocks+=1
    assert T.separating_partition(A) is None
    for I in combinations(range(5),3):
        G=T.gram([A[i] for i in I],3)
        assert T.det(G)>0
        if I==(0,3,4):
            assert sum(G[i][i] for i in range(3))==18
            assert sum(T.det([[G[i][j] for j in J] for i in J]) for J in combinations(range(3),2))==21
            assert T.det(G)==1
            assert T.positive(G,Q(49,1000)) and not T.positive(G,Q(1,20))
        else:
            assert T.positive(G,Q(1,16))
        frame+=1
    lo,hi=T.stability_square_bracket(A,36)
    assert Q(49,1000)<lo<=hi<Q(1,20)
    for B in combinations(A,4):
        mask,X,Y=T.separating_partition(B)
        assert sorted(X)!=sorted(Y)
        assert all(sorted(T.dot(v,z) for z in X)==sorted(T.dot(v,z) for z in Y) for v in B)
        collisions+=1
    for seed in range(84):
        X,Y=[[tuple(rng.randrange(-7,8) for i in range(3)) for k in range(2)] for j in range(2)]
        a,b=Q(rng.randrange(20),19),Q(rng.randrange(20),19)
        D=[sum((u-v)**2 for u,v in zip(x,y)) for x in X for y in Y]
        aa,bb=max(Q(0),a+b-1),min(a,b)
        cost=min(T.dot(D,(h,a-h,b-h,1-a-b+h)) for h in (aa,bb))
        assert T.w2_square(X,Y,a,b)==cost
        E=sum(T.w2_square([(T.dot(e,x),) for x in X],[(T.dot(e,y),) for y in Y],a,b) for e in A)
        assert lo*cost<=E
        pairs+=1
    for n in range(1,30):
        u=(Q(n,7),Q(2-n,9),Q(1))
        v=(Q(1),Q(n-3,8),Q(n,11))
        lhs=sum(min(T.dot(row,u)**2,T.dot(row,v)**2) for row in A)
        all_cost=[]
        for k in range(1<<len(A)):
            all_cost.append(sum(T.dot(row,u if k>>i&1 else v)**2 for i,row in enumerate(A)))
            partitions+=1
        assert lhs==min(all_cost)
    print(f"forced mass blocks={blocks}; exact subframe Grams={frame}; "
          f"four-projection collisions={collisions}; weighted W2 comparisons={pairs}; "
          f"amplitude partition evaluations={partitions}")
if __name__=="__main__":
    main()
