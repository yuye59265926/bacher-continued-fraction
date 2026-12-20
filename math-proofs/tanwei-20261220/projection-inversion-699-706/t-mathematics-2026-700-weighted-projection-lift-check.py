"""Author replay for #700/A223 (stdlib only)."""
from fractions import Fraction as Q
from random import Random
try:
    import t_tool_2026_weighted_projection_lift as T
except ModuleNotFoundError:
    from importlib.util import spec_from_file_location,module_from_spec
    from pathlib import Path
    spec=spec_from_file_location("t_tool_2026_weighted_projection_lift",
        Path(__file__).with_name("t-tool-2026-weighted-projection-lift.py"))
    T=module_from_spec(spec)
    spec.loader.exec_module(T)

def data(xs,weights):
    den=sum(weights)
    return [(tuple(z),Q(a,den)) for z,a in zip(xs,weights)]

def signature(P,e):
    d={}
    for z,w in P:
        g=T.dot(e,z);d[g]=d.get(g,0)+w
    return {x:w for x,w in d.items() if w}

def main():
    rng=Random(700)
    runs=parts=constraints=relays=0
    for t in (Q(-3),Q(8,15),Q(7,4),Q(3)):
        L=((0,1),(1,0),(-1,1),(-t,1))
        for k,l in ((1,3),(2,2),(2,4),(3,4),(4,4),(4,4)):
            for z in range(3):
                P=data([[rng.randrange(-5,6),rng.randrange(-5,6)] for _ in range(k)],
                       [1]+[rng.randrange(1,10)*10**z for _ in range(k-1)])
                R=data([[rng.randrange(-5,6),rng.randrange(-5,6)] for _ in range(l)],
                       [2]+[rng.randrange(1,13) for _ in range(l-1)])
                ret=T.coupling_from_projections(P,R,L)
                H=ret["coupling"];N=ret["pieces"]
                assert all(x>=0 for x in H)
                assert [sum(H[i*l:i*l+l]) for i in range(k)]==[w for x,w in P]
                assert [sum(H[i*l+j] for i in range(k)) for j in range(l)]==[w for x,w in R]
                G=ret["direction_couplings"]
                pieces=list(T.decompose(G,4,k,l))
                assert N==len(pieces) and sum(a for a,v in pieces)==1
                A=T.coupling_constraints(4,k,l)
                assert all(a>0 and T.kernel_step(A,v) is None for a,v in pieces)
                for a,v in pieces:
                    assert [T.dot(row,v) for row in A]==[0]*(len(A)-1)+[1]
                    assert sum(w>0 for w in v)<=1+3*(k+l-1)
                assert [sum(a*v[h] for a,v in pieces) for h in range(len(G))]==list(G)
                runs+=1;parts+=N;constraints+=len(G)
    L=((0,1),(1,0),(-1,1),(-2,1))
    P=data([(0,0),(-2,-1),(-3,-4),(-1,-3)],[1,1,1,1])
    R=data([(-1,0),(0,-1),(-2,-4),(-3,-3)],[1,1,1,1])
    X,Y=T.coupling_from_projections(P,R,L)["counterexample"]
    assert dict(X)!=dict(Y) and all(signature(X,e)==signature(Y,e) for e in L)
    # The algorithm may construct an exact collision even from nonidentical observed data.
    X,Y=T.coupling_from_projections(data([(0,0)],[1]),data([(1,1)],[1]),[(1,0)])["counterexample"]
    assert dict(X)!=dict(Y) and signature(X,(1,0))==signature(Y,(1,0))
    A=[(-2,0),(0,0),(3,1)]
    B=[(0,0),(2,-1),(5,1)]
    D=[max(abs(x-y) for x,y in zip(p,q)) for p in A for q in B]
    for i in range(50):
        G=[Q(rng.randrange(2,16),97) for _ in range(9)]
        m=min(sum(G[3:6]),sum(G[h*3] for h in range(3)))*Q(4,5)
        C=T.cancel_common(G,3,3,1,0,m)
        assert sum(C)==sum(G)-m
        assert [sum(C[h*3:h*3+3]) for h in range(3)]==[sum(G[h*3:h*3+3])-(m if h==1 else 0) for h in range(3)]
        assert [sum(C[h*3+j] for h in range(3)) for j in range(3)]==[sum(G[h*3+j] for h in range(3))-(m if j==0 else 0) for j in range(3)]
        for p in (1,2,3):
            assert sum(g*x**p for g,x in zip(C,D))<=2**(p-1)*sum(g*x**p for g,x in zip(G,D))
            relays+=1
    print(f"common-mass exact relay checks={relays}")
    print(f"arbitrary-weight input pairs={runs}; exact vertex pieces={parts}; "
          f"coupling-coordinate reconstructions={constraints}; actual collision controls=2")
if __name__=="__main__":
    main()
