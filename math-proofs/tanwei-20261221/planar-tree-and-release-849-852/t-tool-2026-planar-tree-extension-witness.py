"""A372: unit planar caterpillar with no bounded-arity boundary test.
Coordinates are rational with squared norm 3/4*x0^2 + sum_{j>0} xj^2.
Exports strict full-placement witnesses for each deletion and optional SPD Gram.
Standard library only.
"""
from fractions import Fraction as F

def norm2(x):
    return F(3,4)*x[0]**2+sum(a*a for a in x[1:])

def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))

def inner(a,b):
    return F(3,4)*a[0]*b[0]+sum(x*y for x,y in zip(a[1:],b[1:]))

def chart(i):
    return F(i),F(i%2,2)

def caterpillar(n):
    """First n vertices internal, next two virtual endpoint leaves, then vertical leaves."""
    if not isinstance(n,int) or n<1:
        raise ValueError("positive internal path length")
    Q=[chart(i) for i in range(n)]
    B=[chart(-1),chart(n)]+[(F(i),chart(i)[1]+(1 if i%2 else -1)) for i in range(n)]
    E=[(n,0)]+[(i,i+1) for i in range(n-1)]+[(n-1,n+1)]
    E.extend((i,n+2+i) for i in range(n))
    return tuple(Q+B),tuple(E),tuple(range(n,2*n+2))

def shrink_direction(n,missing):
    """Planar displacement, zero on all other leaves; each edge strain exactly -1."""
    P,E,B=caterpillar(n)
    if missing not in B:
        raise ValueError("missing must be the global index of one leaf")
    side=[1 if i%2 else -1 for i in range(n)]
    dy={i:F(side[i]) for i in range(n)}
    dy[-1]=dy[n]=F(0)
    if missing>=n+2:
        j=missing-(n+2)
        dy[j]=-2*n*side[j]
    dx_step=[(F(-1)-F(1 if i%2==0 else -1,2)*(dy[i+1]-dy[i]))/F(3,4)
             for i in range(-1,n)]
    dx={-1:-sum(dx_step) if missing==n else F(0)}
    for i,t in enumerate(dx_step,-1):
        dx[i+1]=dx[i]+t
    out=[(dx[i],dy[i]) for i in range(n)]+[(dx[-1],dy[-1]),(dx[n],dy[n])]+[(F(0),F(0))]*n
    if missing>=n+2:
        j=missing-(n+2)
        out[missing]=(dx[j],dy[j]-side[j])
    assert all(out[b]==(0,0) for b in B if b!=missing)
    assert all(inner(sub(P[j],P[i]),sub(out[j],out[i]))==-1 for i,j in E)
    return tuple(out)

def witnesses(n,missing=None,positive_gram=False):
    """Returns (points, edges, boundary IDs, witness, expansion).
    points: prescribed boundary part (and original expanded interior for reference).
    witness exists when a single boundary leaf is released; None for full obstruction.
    If positive_gram, uses independent private coordinates for non-ground leaves.
    """
    P,E,B=caterpillar(n)
    M=10*(n+1);h=F(1,M*M);s=1+h/4
    Z=tuple((s*x,s*y) for x,y in P)
    V=None
    if missing is not None:
        U=shrink_direction(n,missing)
        V=tuple((s*(x+h*u),s*(y+h*v)) for (x,y),(u,v) in zip(P,U))
    ground=Z[B[0]]
    Z=tuple(sub(p,ground) for p in Z)
    if V is not None:
        V=tuple(sub(p,ground) for p in V)
    if positive_gram:
        d=len(B)-1
        ix={b:j for j,b in enumerate(B[1:])}
        def lift(p,id):
            return p+tuple(F(1,4*M) if ix.get(id,-1)==j else F(0) for j in range(d))
        Z=tuple(lift(p,j) for j,p in enumerate(Z))
        if V is not None:
            V=tuple(lift(p,j if j!=missing else -1) for j,p in enumerate(V))
    if V is not None:
        assert all(Z[b]==V[b] for b in B if b!=missing)
        assert all(norm2(sub(V[i],V[j]))<1 for i,j in E)
    return Z,E,B,V,s

def boundary_gram(n,positive_gram=True):
    Z,_,B,_,_=witnesses(n,positive_gram=positive_gram)
    return tuple(tuple(inner(Z[i],Z[j]) for j in B[1:]) for i in B[1:])

if __name__=="__main__":
    n=12
    for j in (n,n+1,n+2+n//2):
        Z,E,B,V,s=witnesses(n,j,True)
        print("release",j,"max squared length",float(max(norm2(sub(V[i],V[k])) for i,k in E)))
    print("full prescribed expansion",s)
