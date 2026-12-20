"""Author replay for #651/A174. Independent exact polygon integration."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
from random import Random
from stratum_mixed_cells import stratum_density, stratum_witness
from curved_jump_ma import surface_density
from transverse_level_density import det, mixed_det


def add(u,v):
    return tuple(x+y for x,y in zip(u,v))


def cross(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])


def hull(points):
    pts=sorted(set(points))
    if len(pts)<3:
        return pts
    def half(pts):
        L=[]
        for p in pts:
            while len(L)>1 and cross(L[-2],L[-1],p)<=0:
                L.pop()
            L.append(p)
        return L
    return half(pts)[:-1]+half(pts[::-1])[:-1]


def polygon_direct(P,A,G):
    # This comparison does not call A174, use lifts, or enumerate cells.
    # d=3 or 4, so midpoint quadrature integrates the determinant exactly.
    d=len(P)
    k=d-2
    assert d in (3,4)
    total=Q(0)
    for signs in product((0,1),repeat=d):
        J=[i for i in range(d) if signs[i]]
        XY=hull([tuple(sum(w[h] for w in pts) for h in range(2))
                 for pts in product(*(P[i] for i in J))])
        if len(XY)<3:
            continue
        X=[[sum(A[i][a][b] for i in J) for b in range(k)] for a in range(k)]
        def f(t):
            return det([[X[a][b]-sum(t[h]*G[h][a][b] for h in range(2))
                         for b in range(k)] for a in range(k)])
        z=XY[0]
        for u,v in zip(XY[1:],XY[2:]):
            S=cross(z,u,v)
            assert S>0
            midpoint=lambda a,b: tuple(Q(x+y,2) for x,y in zip(a,b))
            total+=(-1)**(d-len(J))*Q(S,6)*(f(midpoint(z,u))+f(midpoint(z,v))+f(midpoint(u,v)))
    return total/factorial(d)


def evaluate(P,A,G,rng):
    for _ in range(10):
        H=[[rng.randrange(10**8) for _ in C] for C in P]
        try:
            return stratum_density(P,A,G,H)["density"]
        except ValueError as exc:
            if "nongeneric" not in str(exc):
                raise
    raise AssertionError("unexpected persistent nongeneric heights")


def random_polygons(rng):
    count=monotone=positive=0
    for d in (3,4):
        k=d-2
        for _ in range(36):
            pts=[tuple(sorted({(rng.randrange(4),rng.randrange(4)) for j in range(rng.randrange(1,4))}))
                 for i in range(d)]
            if k==1:
                G=[((-1,),),((-2,),)]
                A=[((rng.randrange(3),),) for i in range(d)]
            else:
                G=[((-1,0),(0,0)),((-1,-1),(-1,-1))]
                A=[]
                for i in range(d):
                    u,v=rng.randrange(2),rng.randrange(3)
                    A.append(((u*u,u*v),(u*v,v*v)))
            C=evaluate(pts,A,G,rng)
            target=polygon_direct(pts,A,G)
            W=stratum_witness(pts,A,G)
            assert C==target>=0
            assert bool(W)==bool(C)
            if W:
                assert 0<W["lower"]<=C
                # Force the witness's cell using just three-level lifting:
                # low selected points, high others. Even if other cells
                # are degenerate, the designated cell is genuinely exposed.
                V=[[p for j,p in enumerate(L) if j in F] for L,F in zip(pts,W["cell"])]
                assert polygon_direct(V,A,G)==W["lower"]
                positive+=1
            sub=[C[:max(1,len(C)-1)] for C in pts]
            assert evaluate(sub,A,G,rng)<=C
            monotone+=1;count+=1
    return count,positive,monotone


def lines(rng):
    total=0
    for d in range(2,6):
        k=d-1
        for _ in range(6):
            w=[rng.randrange(3) for i in range(d)]
            G=[tuple(tuple(-int(a==b) for b in range(k)) for a in range(k))]
            A=[tuple(tuple(rng.randrange(3) if a==b else 0 for b in range(k))
                     for a in range(k)) for i in range(d)]
            P=[[(0,)] if u==0 else [(0,),(u,)] for u in w]
            B=[tuple(tuple(A[i][a][b]+(w[i] if a==b else 0) for b in range(k))
                     for a in range(k)) for i in range(d)]
            assert evaluate(P,A,G,rng)==surface_density(A,B,w)
            total+=1
    return total


def controls(rng):
    # Curved codimension two, three non-rectangular full slope polytopes.
    P=[[(0,0),(1,0),(0,1)],[(0,0),(2,0),(0,1)],[(0,0),(0,1),(1,1)]]
    A=[((0,),),((1,),),((2,),)]
    G=[((-1,),),((-2,),)]
    exact=polygon_direct(P,A,G)
    assert exact==evaluate(P,A,G,rng)>0
    # If P_i unchanged when all ranks available separately, one normal/tangent
    # reuse can still be forbidden (normal slots 2 and 3 parallel).
    P=[[(0,0),(1,0)],[(0,0),(0,1)],[(0,0),(0,1)]]
    G=[((0,),),((0,),)]
    assert evaluate(P,[((1,),),((0,),),((0,),)],G,rng)==0
    assert stratum_witness(P,[((1,),),((0,),),((0,),)],G) is None
    # A nonpolytope certificate: these endpoints lie inside the unit circle
    # centered at (2,2), furnishing exactly its full vertical width.
    P=[[(2,1),(2,3)],[(0,0),(1,0)],[(0,0)]]
    assert stratum_witness(P,[((0,),),((0,),),((1,),)],G)["lower"]==Q(1,3)
    # No tangent or no normal coordinates.
    assert evaluate([[(0,0),(1,0)],[(0,0),(0,1)]],[(),()],[(),()],rng)==Q(1,2)
    eye=((1,0),(0,1))
    assert evaluate([[()],[()]],[eye,eye],[],rng)==mixed_det([eye,eye])==1
    # A full 2D lower cell with three points in one color may be skipped
    # squarefreely but degeneracy in its combined faces must be rejected.
    try:
        stratum_density([[(0,0),(1,0),(0,1)],[(0,0),(1,0)],[(0,0)]],
                        [((1,),)]*3,G,[[0,0,0],[0,0],[0]])
    except ValueError as exc:
        assert "nongeneric" in str(exc)
    else:
        raise AssertionError("expected explicit nongeneric rejection")
    try:
        evaluate([[(0,0),(1,0)],[(0,0),(0,1)],[(0,0)]],
                 [((-1,),),((1,),),((1,),)],G,rng)
    except ValueError as exc:
        assert "non-PSD" in str(exc)
    else:
        raise AssertionError("negative trace should be rejected")
    return exact,7


if __name__=="__main__":
    rng=Random(651174)
    ca,positive,mono=random_polygons(rng)
    ln=lines(rng)
    exact,n=controls(rng)
    print("PASS #651 A174:",ca,"independent polygon checks",positive,"positive;",
          mono,"nested spectra;",ln,"single-seam cross-checks;",n,
          "structured controls; coupled curved density",exact)
