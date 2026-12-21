"""A286: two diagonal resolvents, two known attachment points.
Exact SymPy rational functions. Physical normalization scale is free.
"""
from fractions import Fraction as F
from dataclasses import dataclass
import sympy as S
z=S.Symbol('z')


def _f(x):
    a,b=S.sympify(x).as_numer_denom()
    return F(int(a),int(b))


def _poly(a):
    return S.Poly(a,z,domain=S.QQ)


def _nf(G):
    A,B=map(_poly,S.fraction(S.cancel(G)))
    c=B.LC()
    return A.mul_ground(1/c),B.monic()


def _diag(G):
    A,B=_nf(G)
    q,_=B.div(A)
    d=S.cancel(q.as_expr()-z)
    if d.has(z):
        raise ValueError("not a normalized diagonal resolvent")
    return d


def _lead(R):
    A,B=_nf(R)
    if A.degree()+1!=B.degree() or A.LC()<=0:
        raise ValueError("not nonzero with positive leading self-energy")
    return A.LC()


def cross_square(Ga,Gb,n,d):
    """Exact cross-resolvent square, full simple visibility, n<=2d+1."""
    if d<1 or n<d+1 or n>2*d+1:
        raise ValueError("distance-degree premise not met")
    A,P=_nf(Ga)
    B,Q=_nf(Gb)
    if P.degree()<Q.degree():
        A,B,P,Q=B,A,Q,P
    if (P.degree()!=n or A.degree()!=n-1 or A.LC()!=1
        or B.degree()!=Q.degree()-1 or B.LC()!=1 or P.gcd(P.diff()).degree()!=0
        or not P.rem(Q).is_zero):
        raise ValueError("require one simple full denominator and its divisor")
    B=B*P.exquo(Q)
    W=(A*B).rem(P)
    if W.is_zero or W.degree()!=2*(n-d-1) or W.LC()<=0:
        raise ValueError("invalid cofactor square")
    return S.cancel(W.as_expr()/P.as_expr()**2)


def _strip(G,k):
    d,b=[],[]
    for i in range(k):
        v=_diag(G)
        D=S.cancel(z+v-1/G)
        s=_lead(D)
        d.append(v)
        b.append(s)
        G=S.cancel(D/s)
    return tuple(d),tuple(b),G


def _end(G,k):
    a,q,C=_strip(G,k)
    H=F(0)
    t=S.Integer(1)
    for i in range(k):
        H=S.cancel(1/(z+a[i]-(q[i-1]*H if i else 0)))
        t=S.cancel(t*q[i]*H**2)
    R=q[-1]*H if q else S.Integer(0)
    return a,q,S.cancel(1/(1/C-R)),R,t


def _only_poles(R,D):
    A,B=_nf(R)
    H=B.gcd(D).monic()
    if H.degree()!=D.degree():
        raise ValueError("interior pole absent in diagonal self-energy")
    if H.gcd(B.exquo(H)).degree()!=0:
        raise ValueError("interior pole not simple")
    N=(A*S.invert(B.exquo(H),H)).rem(H)
    return N,S.cancel(N.as_expr()/H.as_expr())


@dataclass(frozen=True)
class Core:
    diagonals: tuple
    squares: tuple
    attach: tuple
    residuals: tuple


def separate_with_square(Ga,Gb,Gab2,outer_left,inner,outer_right):
    """Recover two attachment residuals using certified rank-one residues.

    inner is the number of vertices strictly between the attachments.
    """
    if min(outer_left,inner,outer_right)<0:
        raise ValueError("negative length")
    dl,ql,A,Rl,tl=_end(Ga,outer_left)
    dr,qr,B,Rr,tr=_end(Gb,outer_right)
    X=S.cancel(Gab2/(tl*tr))
    det=S.cancel(A*B-X)
    U,V=S.cancel(B/det),S.cancel(A/det)
    beta2=S.cancel(X/det**2)
    da,db=_diag(1/U),_diag(1/V)
    RA,RB=S.cancel(z+da-Rl-U),S.cancel(z+db-Rr-V)
    N,W=_nf(beta2)
    if N.degree()!=0 or N.LC()<=0 or W.degree()!=2*inner:
        raise ValueError("wrong internal path degree")
    _,fac=W.factor_list()
    if any(e!=2 for f,e in fac):
        raise ValueError("interior determinant not a square of a simple polynomial")
    D=_poly(prod(f.monic().as_expr() for f,e in fac))
    if inner==0:
        mid,qs=(),(N.LC(),)
    else:
        P,alpha=_only_poles(RA,D)
        Q,gamma=_only_poles(RB,D)
        if not (P*Q-_poly(N.LC())).rem(D).is_zero:
            raise ValueError("overlapping hidden residue: saturation fails")
        qa,qb=_lead(alpha),_lead(gamma)
        dd,bb,G=_strip(S.cancel(alpha/qa),inner-1)
        last=_diag(G)
        if S.cancel(G-1/(z+last))!=0:
            raise ValueError("interior path not fully peeled")
        mid,qs=dd+(last,),(qa,)+bb+(qb,)
        if prod(qs)!=N.LC():
            raise ValueError("interior coupling product mismatch")
        RA,RB=S.cancel(RA-alpha),S.cancel(RB-gamma)
    return Core(dl+(da,)+mid+(db,)+dr[::-1],ql+qs+qr[::-1],
                (outer_left,outer_left+inner+1),(RA,RB))


def prod(a):
    p=1
    for x in a:
        p*=x
    return p


def separate(Ga,Gb,n,outer_left,inner,outer_right):
    d=outer_left+inner+1+outer_right
    return separate_with_square(Ga,Gb,cross_square(Ga,Gb,n,d),
                                outer_left,inner,outer_right)


def complete_tails(core,tail_lengths):
    """Recover normalized diagonal and edge squares for two single tails."""
    if len(tail_lengths)!=2:
        raise ValueError("need two tail lengths")
    D=list(core.diagonals)
    E=[(i,i+1,q) for i,q in enumerate(core.squares)]
    for start,R,k in zip(core.attach,core.residuals,tail_lengths):
        if k<0:
            raise ValueError("negative tail length")
        if k==0:
            if R!=0:
                raise ValueError("nonzero response at zero-length tail")
            continue
        a=_lead(R)
        d,q,C=_strip(S.cancel(R/a),k-1)
        last=_diag(C)
        if S.cancel(C-1/(z+last))!=0:
            raise ValueError("tail not a single path of given length")
        v=start
        for x,y in zip(d+(last,),(a,)+q):
            j=len(D)
            D.append(x)
            E.append((v,j,y))
            v=j
    return tuple(map(_f,D)),tuple((u,v,_f(q)) for u,v,q in E)


def relative_physical(D,E,root=0,root_mass=1):
    """Recover physical masses/weights from a singular PSD tree of squares."""
    from functools import lru_cache
    D=tuple(map(F,D))
    E=tuple((i,j,F(q)) for i,j,q in E)
    A=[[] for _ in D]
    n=len(D)
    m=F(root_mass)
    if n<2 or len(E)!=n-1 or m<=0 or not 0<=root<n:
        raise ValueError("require a tree and positive root mass")
    for i,j,q in E:
        if not(0<=i<n and 0<=j<n and i!=j and q>0):
            raise ValueError("invalid edge square")
        A[i].append((j,q))
        A[j].append((i,q))
    known={root}
    Q=[root]
    while Q:
        for j,q in A[Q.pop()]:
            if j not in known:
                known.add(j)
                Q.append(j)
    if len(known)!=n:
        raise ValueError("not a tree")

    @lru_cache(None)
    def C(v,u):
        a=D[v]-sum(q*C(j,v) for j,q in A[v] if j!=u)
        if a<=0:
            raise ValueError("pinned block not positive")
        return 1/a

    M=[F(0)]*len(D)
    W={}
    M[root]=m
    stack=[(root,-1)]
    while stack:
        v,u=stack.pop()
        for j,q in A[v]:
            if j!=u:
                c=C(j,v)
                M[j]=M[v]*q*c*c
                W[(min(v,j),max(v,j))]=M[v]*q*c
                stack.append((j,v))
    if any(sum(W[(min(v,j),max(v,j))] for j,q in A[v])!=D[v]*M[v] for v in range(n)):
        raise ValueError("no positive Laplacian zero mode")
    return tuple(M),tuple((i,j,W[(min(i,j),max(i,j))]) for i,j,q in E)


def diagonal_from_common_jets(full_denominator,jets):
    """Recover a diagonal numerator from n jets when degree-n P is known."""
    P=_poly(full_denominator).monic()
    n=P.degree()
    a=tuple(S.Rational(F(x)) for x in jets)
    if n<1 or len(a)<n or a[0]!=1:
        raise ValueError("need derivatives through n-1 for the common denominator")
    N=sum(a[j]*sum(P.nth(k)*z**(k-j-1) for k in range(j+1,n+1))
          for j in range(n))
    return S.cancel(N/P.as_expr())
