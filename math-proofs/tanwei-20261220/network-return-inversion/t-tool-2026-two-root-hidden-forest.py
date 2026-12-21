"""A285. Two endpoint-return functions and a single hidden attachment.

Small exact SymPy implementation for rational data. The mathematical
core result also allows a branched observed core; this tool uses a path.
"""
from fractions import Fraction as F
from dataclasses import dataclass
from math import factorial,prod
from functools import lru_cache
import sympy as S

z=S.Symbol("z")


def _q(x):
    return S.Rational(F(x))


def _f(x):
    return F(int(x.p),int(x.q))


def _poly_fraction(G):
    return tuple(S.Poly(x,z,domain=S.QQ) for x in S.fraction(S.cancel(G)))


def _diagonal(G):
    N,D=_poly_fraction(G)
    P,_=D.div(N)
    if S.cancel(P.as_expr()-z).has(z):
        raise ValueError("not a normalized resolvent")
    return S.cancel(P.as_expr()-z)


def _sigma(R):
    A,B=_poly_fraction(R)
    if A.degree()+1!=B.degree() or A.LC()/B.LC()<=0:
        raise ValueError("require a nonzero positive-leading self-energy")
    return A.LC()/B.LC()


def _strip(G,k):
    d,b=[],[]
    for _ in range(k):
        a=_diagonal(G)
        R=S.cancel(z+a-1/G)
        q=_sigma(R)
        d.append(a)
        b.append(q)
        G=S.cancel(R/q)
    return tuple(d),tuple(b),G


def _arm_response(d,b):
    if not d:
        return S.Integer(0)
    C=1/(z+d[0])
    for i in range(1,len(d)):
        C=S.cancel(1/(z+d[i]-b[i-1]*C))
    return S.cancel(b[-1]*C)


@dataclass(frozen=True)
class Core:
    diagonals: tuple
    squares: tuple
    center: int
    residual: object


def path_core(left,right,l,r):
    """Endpoint resolvents, known distances l,r to a single attachment."""
    if l<0 or r<0 or l+r<1:
        raise ValueError("require two distinct endpoint sensors")
    a,b,C=_strip(S.cancel(left),l)
    d,e,D=_strip(S.cancel(right),r)
    R1=_arm_response(a,b)
    R2=_arm_response(d,e)
    G=S.cancel(1/(1/C-R1))
    H=S.cancel(1/(1/D-R2))
    if G!=H:
        raise ValueError("inconsistent center return")
    q=_diagonal(G)
    residual=S.cancel(z+q-1/G-R1-R2)
    return Core(a+(q,)+d[::-1],b+e[::-1],l,residual)


def path_hair(R,length):
    """Pinned path from its self-energy; return diagonals, attachment+inner squares."""
    if length<1:
        raise ValueError("positive length of hair required")
    q=_sigma(R)
    d,b,G=_strip(S.cancel(R/q),length-1)
    a=_diagonal(G)
    if S.cancel(G-1/(z+a))!=0:
        raise ValueError("wrong hair length for a single path")
    return d+(a,),(q,)+b


def assemble(core,pieces):
    """Attach rational response pieces as hairs. Requires they sum to residual."""
    pieces=tuple(pieces)
    if S.cancel(sum(R for R,k in pieces)-core.residual)!=0:
        raise ValueError("pieces do not give the residual response")
    D=list(core.diagonals)
    E=[(i,i+1,q) for i,q in enumerate(core.squares)]
    for R,k in pieces:
        d,b=path_hair(R,k)
        a=core.center
        for x,q in zip(d,b):
            j=len(D)
            E.append((a,j,q))
            D.append(x)
            a=j
    return tuple(map(_f,D)),tuple((i,j,_f(q)) for i,j,q in E)


def physical(D,E,base=0,mass=1):
    """Convert a rational PSD tree coefficient set with positive kernel."""
    D=tuple(map(F,D))
    E=tuple((i,j,F(q)) for i,j,q in E)
    n=len(D)
    mass=F(mass)
    if mass<=0 or not 0<=base<n or len(E)!=n-1 or any(
        not(0<=i<n and 0<=j<n) or i==j or q<=0 for i,j,q in E
    ):
        raise ValueError("invalid tree signs, size or mass")
    A=[[] for _ in D]
    for i,j,q in E:
        A[i].append((j,q))
        A[j].append((i,q))
    seen={base}
    todo=[base]
    while todo:
        for v,q in A[todo.pop()]:
            if v not in seen:
                seen.add(v)
                todo.append(v)
    if len(seen)!=n:
        raise ValueError("not a connected tree")

    @lru_cache(None)
    def C(v,u):
        K=D[v]-sum(q*C(j,v) for j,q in A[v] if j!=u)
        if K<=0:
            raise ValueError("nonpositive pinned zero-parameter pivot")
        return 1/K

    M=[F(0)]*n
    M[base]=mass
    stack=[(base,-1)]
    W={}
    while stack:
        v,u=stack.pop()
        for j,q in A[v]:
            if j!=u:
                f=C(j,v)
                M[j]=M[v]*q*f*f
                W[(min(v,j),max(v,j))]=M[v]*q*f
                stack.append((j,v))
    for v in range(n):
        if sum(W[(min(v,j),max(v,j))] for j,q in A[v])!=D[v]*M[v]:
            raise ValueError("no positive zero mode for these coefficients")
    return tuple(M),tuple((i,j,W[(min(i,j),max(i,j))]) for i,j,q in E)


def diagonal_return(D,E,root):
    """Exact rational forward response for a symmetric coefficient tree."""
    A=[[] for _ in D]
    for a,b,q in E:
        A[a].append((b,_q(q)))
        A[b].append((a,_q(q)))
    def rec(v,u):
        return S.cancel(1/(z+_q(D[v])-sum(q*rec(j,v) for j,q in A[v] if j!=u)))
    return rec(root,-1)


def forest_count(forest):
    """Number of labelled completions when all hidden pinned poles visible.

    Each tree is the tuple of its child trees; a singleton is ().
    """
    sizes=[]
    def visit(t):
        n=1+sum(visit(a) for a in t)
        sizes.append(n)
        return n
    k=sum(visit(t) for t in forest)
    return factorial(k)//prod(sizes)
