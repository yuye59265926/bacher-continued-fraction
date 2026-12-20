"""Author exact replay #704/A227."""
from fractions import Fraction as Q
from itertools import product
from random import Random
try:
    import t_tool_2026_planar_direction_design as T
except ModuleNotFoundError:
    from importlib.util import spec_from_file_location,module_from_spec
    from pathlib import Path
    spec=spec_from_file_location("t_tool_2026_planar_direction_design",
        Path(__file__).with_name("t-tool-2026-planar-direction-design.py"))
    T=module_from_spec(spec)
    spec.loader.exec_module(T)

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def main():
    roots=blocks=partitions=0
    for m in range(3,257):
        q=m;k=1
        while q%2==0:q//=2;k*=2
        Z=T.signed_regular(m)
        if q==1:
            assert Z is None
            continue
        assert [z%m for z in Z]==list(range(m))
        for j in range(k):
            block=[Z[i] for i in range(j,m,k)]
            assert set(block)=={(j+2*k*l)%(2*m) for l in range(q)}
            blocks+=1
        roots+=1
    Z=T.improved_four();lo,hi=T.polygon_bound(Z)
    assert Q(27,10)<lo<hi<Q(14,5)
    assert Q(14,5)**2<8 # strict improvement over 2 sqrt(2)
    S=((1,0),(0,1),(-1,0),(0,-1))
    u,v=T.polygon_bound(S)
    assert u*u<8<v*v
    # Scalar-product split identity behind the general p inverse formula.
    rng=Random(704)
    A=[(1,0),(0,1),(1,1),(2,-1)]
    for p in (1,2,3,4):
        for case in range(42):
            h,u,v=[[rng.randrange(-13,14) for j in range(2)] for _ in range(3)]
            U=[];V=[]
            for a in A:
                x,y,z=dot(a,h),dot(a,u),dot(a,v)
                U.append(Q(abs(x+y)**p+abs(x-y)**p,2))
                V.append(Q(abs(x+z)**p+abs(x-z)**p,2))
            assert sum(min(a,b) for a,b in zip(U,V))==min(sum(U[j] if b else V[j] for j,b in enumerate(I))
                for I in product((0,1),repeat=len(A)))
            partitions+=1
    print(f"balanced root designs={roots}; exact zero-sum blocks={blocks}; p-split identities={partitions}")
    print("rational four-design bound:",lo,hi)
if __name__=="__main__":
    main()
