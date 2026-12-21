"""A341: uniform balanced square couplings, actual nonzero budgets.

Standard library. Odd subdivisions preserve exact uniform row and column
margins. The path-response routines compute a certified rational enclosure
of the two-step gap when every edge of a regular bipartite base graph was
subdivided to the same odd length, and its nontrivial normalized adjacency
eigenvalue nu_2 is known exactly as a rational (or bracketed externally).
"""
from fractions import Fraction as Q


def f(x):
    if not isinstance(x,(int,str,Q)):
        raise TypeError("use exact rational values")
    return Q(x)


def norm(P):
    P=tuple(tuple(map(f,row)) for row in P)
    m=len(P)
    if m<2 or any(len(row)!=m or any(x<0 for x in row) or sum(row)!=Q(1,m) for row in P):
        raise ValueError("need a square table with uniform positive margins")
    if any(sum(col)!=Q(1,m) for col in zip(*P)):
        raise ValueError("need uniform columns too")
    return tuple(tuple(m*x for x in row) for row in P)


def components(G):
    rem=set(range(len(G)))
    res=[]
    while rem:
        x=min(rem)
        A={x}
        todo=[x]
        while todo:
            for y in G[todo.pop()]:
                if y not in A:
                    A.add(y)
                    todo.append(y)
        rem-=A
        res.append(A)
    return res


def contraction_certificate(P):
    """Exact upper-gap witness on a longest degree-two chain, if available.

    For a connected cycle returns its topological description and no
    Rayleigh value; its optimal gap at that support size is sin(pi/m)^2.
    A short chain (length<3) can give only the trivial bound here.
    """
    M=norm(P)
    m=len(M)
    G=[set() for _ in range(2*m)]
    edges={}
    for i in range(m):
        for j,x in enumerate(M[i]):
            if x:
                G[i].add(m+j)
                G[m+j].add(i)
                edges[i,m+j]=x
    P0=components(G)
    if len(P0)>1:
        A=P0[0]
        v=tuple((2*m-len(A)) if i in A else -len(A) for i in range(2*m))
        return dict(kind="disconnected",gamma=Q(0),bound=Q(0),vector=v)
    V={i for i in range(2*m) if len(G[i])!=2}
    if not V:
        return dict(kind="cycle",m=m,excess=0,chains=())
    stored=set()
    walks=[]
    for start in sorted(V):
        for neighbor in sorted(G[start]):
            x,y=start,neighbor
            e=tuple(sorted((x,y)))
            if e in stored:
                continue
            stored.add(e)
            P=[x,y]
            while y not in V:
                z=next(iter(G[y]-{x}))
                stored.add(tuple(sorted((y,z))))
                P.append(z)
                x,y=y,z
            walks.append(tuple(P))
    assert len(stored)==len(edges)
    path=max(walks,key=len)
    ell=len(path)-1
    r=dict(kind="chains",chains=tuple(walks),path=path,excess=len(edges)-2*m)
    if ell<3:
        return r | dict(gamma=None,bound=Q(1),vector=None)
    if ell==3:
        w=[1,-1]
    else:
        h=ell//2
        w=[(min(i,h-i) if i<h else -min(i-h,2*h-i) if i<2*h else 0)
           for i in range(1,ell)]
    v=[0]*(2*m)
    for x,y in zip(path[1:-1],w,strict=True):
        v[x]=y
    assert any(v) and sum(v)==0
    g=sum(x*(v[i]-v[j])**2 for (i,j),x in edges.items())/sum(x*x for x in v)
    z=min(Q(1),g)
    return r | dict(gamma=g,bound=z*(2-z),vector=tuple(v))


def subdivide(b,base,pairs):
    """Base has b rows, b columns; insert pairs[j] row/col pairs per edge.
    Returns the exact joint table and the list of original odd-path lengths.
    """
    base=tuple(tuple(e) for e in base)
    pairs=tuple(pairs)
    if (not isinstance(b,int) or b<2 or len(base)!=len(set(base))
            or not all(0<=x<b and 0<=y<b for x,y in base)
            or len(pairs)!=len(base) or any(not isinstance(t,int) or t<0 for t in pairs)):
        raise ValueError("invalid simple bipartite base or pair counts")
    D=[0]*(2*b)
    G=[set() for _ in D]
    for x,y in base:
        D[x]+=1
        D[b+y]+=1
        G[x].add(b+y)
        G[b+y].add(x)
    d=D[0]
    if d<2 or any(v!=d for v in D) or len(components(G))!=1:
        raise ValueError("base must be connected and regular")
    m=b+sum(pairs)
    a=Q(1,d*m)
    z=Q(d-1,d*m)
    P=[[Q(0)]*m for _ in range(m)]
    j=b
    for (x,y),s in zip(base,pairs,strict=True):
        for _ in range(s):
            P[x][j]=a
            P[j][j]=z
            x=j
            j+=1
        P[x][y]=a
    return tuple(map(tuple,P)),tuple(2*s+1 for s in pairs)


def balanced_pairs(edges,extra_pairs):
    if edges<1 or extra_pairs<0:
        raise ValueError("nonnegative extra and a nonempty edge list")
    q,r=divmod(extra_pairs,edges)
    return tuple(q+(i<r) for i in range(edges))


def subdivided_gap_lower(d,L,delta):
    """Both the one-side and the two-step gap are at least this rational
    value, if delta is a certified lower bound for the base one-side gap.
    """
    delta=f(delta)
    if not isinstance(d,int) or d<2 or not isinstance(L,int) or L<1 or not 0<delta<=1:
        raise ValueError("need d>=2, L>=1 and 0<delta<=1")
    return delta/(2*d*(1+delta)*L*L)


def path_response(d,s,mu):
    """Rational effective base eigenvalue F(mu), or None at/below the
    top grounded-interior eigenvalue. Path uses 2*s+1 edges.
    Does not evaluate the trigonometric representation.
    """
    mu=f(mu)
    if not isinstance(d,int) or d<2 or not isinstance(s,int) or s<0:
        raise ValueError("invalid regular degree or length")
    if not s:
        return mu
    a,b=Q(1,d),Q(d-1,d)
    v,w=Q(1),mu
    if w<=0:
        return None
    for j in range(1,2*s):
        beta=b if j%2 else a
        v,w=w,mu*w-beta*beta*v
        if w<=0:
            return None
    return (mu*w-a*v)/(a*b)**s


def gap_bracket(d,s,nu,bits=48):
    """Certified rational enclosure for the two-step gap at rational nu>=0.
    If nu has bounds rather than an exact rational, monotonicity permits
    passing the two bounds separately. No base eigenvalue finder is claimed.
    """
    nu=f(nu)
    if not 0<=nu<=1:
        raise ValueError("nontrivial base eigenvalue must be in [0,1]")
    if not isinstance(bits,int) or bits<1:
        raise ValueError("bits must be positive")
    if not s:
        path_response(d,s,nu)
        return 1-nu*nu,1-nu*nu
    lo,hi=Q(0),Q(1)
    for _ in range(bits):
        z=(lo+hi)/2
        r=path_response(d,s,z)
        if r is None or r<nu:
            lo=z
        elif r==nu:
            return 1-z*z,1-z*z
        else:
            hi=z
    return 1-hi*hi,1-lo*lo

def theta(d,s):
    """One row and one column terminal joined by d disjoint odd strands.
    s>=1 makes the final support simple. Uses exactly d-2 extra cells.
    """
    if not isinstance(d,int) or d<3 or not isinstance(s,int) or s<1:
        raise ValueError("theta requires d>=3 and s>=1")
    m=1+d*s
    a,z=Q(1,d*m),Q(d-1,d*m)
    P=[[Q(0)]*m for _ in range(m)]
    j=1
    for i in range(d):
        x=0
        for _ in range(s):
            P[x][j]=a
            P[j][j]=z
            x=j
            j+=1
        P[x][0]=a
    return tuple(map(tuple,P))


def theta_gap_bracket(d,s,bits=48):
    """Gap at symmetric odd-strand theta; grounded Perron root control."""
    if not isinstance(d,int) or d<3 or not isinstance(s,int) or s<1:
        raise ValueError("theta requires d>=3 and s>=1")
    if not isinstance(bits,int) or bits<1:
        raise ValueError("bits must be a positive integer")
    lo,hi=Q(0),Q(1)
    for _ in range(bits):
        z=(lo+hi)/2
        if path_response(d,s,z) is None:
            lo=z
        else:
            hi=z
    return 1-hi*hi,1-lo*lo
