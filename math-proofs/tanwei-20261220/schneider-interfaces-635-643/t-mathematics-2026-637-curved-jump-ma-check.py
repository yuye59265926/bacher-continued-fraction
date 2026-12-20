"""Author replay for #637/A160. Exact rational; no data files."""
from fractions import Fraction as Q
from itertools import combinations,product
from math import factorial
from random import Random
from shared_shear_bridge import mixed_discriminant
from curved_contact_bridge import inertia
from curved_jump_ma import surface_density,virtual_jump_certificate


def diag(*x):
    return tuple(tuple(a if i==j else 0 for j in range(len(x))) for i,a in enumerate(x))


def outer(v):
    return tuple(tuple(x*y for y in v) for x in v)


def add(*P):
    return tuple(tuple(sum(A[i][j] for A in P) for j in range(len(P[0]))) for i in range(len(P[0])))


def det(A):
    if not A:
        return Q(1)
    return sum((-1)**j*x*det([row[:j]+row[j+1:] for row in A[1:]])
               for j,x in enumerate(A[0]) if x)


def mul(a,b):
    out=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return out


def area_single(A,B):
    # independent method: evaluate the determinant polynomial and integrate
    # the interpolant by explicit Lagrange weights.
    m=len(A)
    out=Q(0)
    for j in range(m+1):
        v=Q(j,m)
        val=det([[(1-v)*x+v*y for x,y in zip(a,b)] for a,b in zip(A,B)])
        cof=[Q(1)]
        for k in range(m+1):
            if j!=k:
                u=Q(k,m)
                cof=mul(cof,(-u/(v-u),1/(v-u)))
        out+=val*sum((x/(i+1) for i,x in enumerate(cof)),Q(0))
    return out


def inclusion_polar(X,Y,q):
    d=len(q)
    out=Q(0)
    for r in range(1,d+1):
        for I in combinations(range(d),r):
            a=add(*(X[i] for i in I))
            b=add(*(Y[i] for i in I))
            out+=(-1)**(d-r)*sum(q[i] for i in I)*area_single(a,b)
    return out/factorial(d)


def verify():
    rng=Random(637)
    polar=0
    for d in range(2,6):
        for _ in range(12):
            G=[rng.randrange(-2,3) for i in range(d-1)]
            q=[rng.randrange(4) for i in range(d)]
            X=[];Y=[]
            for s in q:
                u=[rng.randrange(-2,3) for j in G]
                A=[max(0,s*b)+rng.randrange(4) for b in G]
                X.append(add(diag(*A),outer(u)))
                Y.append(add(diag(*(a-s*b for a,b in zip(A,G))),outer(u)))
            assert surface_density(X,Y,q)==inclusion_polar(X,Y,q)
            polar+=1

    # Identical convex kinks on saddle: endpoint det zero on both sides,
    # all bulk zero, but slope interval interpolation has mass 1/6.
    M=diag(1,0,0);P=diag(0,1,0);G=diag(1,-1)
    out=virtual_jump_certificate((M,)*3,(P,)*3,(1,1,1),G)
    assert out["surface"]==Q(1,6) and out["volume_minus"]==out["volume_plus"]==0
    assert not out["virtual_deficits"]

    # d=4: saddle ambient curvature but elliptic on minimal normal core.
    # f1=max(y1^2/2,y2^2/2+s), f2=y3^2/2, f3=y2^2,
    # f4=y2^2+(min(t,0))^2/2. At any seam point choose tangent-frame jets.
    curved=0
    for y1,y2 in product((Q(-1,4),Q(0),Q(1,5)),repeat=2):
        a=(y1,-y2,0,1)
        # Convert a physical Hf4 limit to tangent/vertical coordinates.
        physical=add(diag(0,2,0,0),outer((-a[0],-a[1],0,1)))
        cols=((1,0,0,a[0]),(0,1,0,a[1]),(0,0,1,0),(0,0,0,1))
        pull=tuple(tuple(sum(u[j]*physical[j][k]*v[k] for j in range(4) for k in range(4))
                        for v in cols) for u in cols)
        assert pull==diag(0,2,0,1)
        # Dgamma^T Hf1 Dgamma has the stated diagonal tangential blocks
        # because its ambient classical Hessians involve y variables only.
        X=(diag(1,0,0,0),diag(0,0,1,0),diag(0,2,0,0),diag(0,2,0,1))
        Y=(diag(0,1,0,0),diag(0,0,1,0),diag(0,2,0,0),diag(0,2,0,0))
        res=virtual_jump_certificate(X,Y,(1,0,0,0),diag(1,-1,0))
        assert res["volume_minus"]==Q(1,12)
        assert res["volume_plus"]==res["surface"]==0 and not res["virtual_deficits"]
        t=-Q(1,9)
        # Negative-phase f4 sheared Hessian PSD, matching limiting x trace.
        assert inertia(diag(-t,2+t,0,1))==(3,0,1)
        curved+=1

    # All zeroth densities at origin, virtual Hall true, trace rank drops
    # on that point; actual model f1=f2 kink above, f3=s^2/2.
    # Nearby on the seam B3 = grad(g) grad(g)^T; hence surface >0.
    V=diag(0,0,1)
    ex=virtual_jump_certificate((M,M,V),(P,P,V),(1,1,0),G)
    assert ex["core"]==(2,) and ex["compressed_inertia"]==(1,1,0)
    assert ex["regular_trace_obstruction"]=="both-curvature-signs"
    for a,b in product((Q(-1,5),Q(0),Q(1,5)),repeat=2):
        R=outer((a,-b,1))
        out=virtual_jump_certificate((M,M,R),(P,P,R),(1,1,0),G)
        assert (out["surface"]>0)==bool(a or b)
        assert out["volume_plus"]==out["volume_minus"]==0
        curved+=1

    # Plane jump where one fixed tangential slot bends the surface measure.
    H=diag(0,0)
    assert virtual_jump_certificate((H,diag(1,0)),(H,diag(1,0)),(1,0),diag(0))["surface"]==Q(1,2)
    return polar,curved

if __name__=="__main__":
    print("author replay: exact subset polarizations, curved phase controls =",verify())
