"""A283. One-point rooted-tree return reconstruction for rational weights.

Mathematical uniqueness for generic real weights is separate from this
small exact rational enumerator. Requires SymPy (polynomials over QQ).
The enumerator refuses hidden-mode data and never splits an irreducible
rational factor; therefore it does NOT exclude arbitrary irrational
competitors on non-generic input.
"""
from fractions import Fraction
from functools import lru_cache
import sympy as S

z=S.Symbol("z")


def _q(q):
    r=Fraction(q)
    return S.Rational(r.numerator,r.denominator)


def _number(q):
    a,b=q.as_numer_denom()
    return Fraction(int(a),int(b))


def canonical(tree):
    """Nested rooted tree is tuple((positive rational edge weight,child),...)."""
    a=tuple((Fraction(w),canonical(child)) for w,child in tree)
    if any(w<=0 for w,child in a):
        raise ValueError("positive edge weights required")
    return tuple(sorted(a))


def size(tree):
    return 1+sum(size(child) for w,child in tree)


def forward(tree):
    """Diagonal (zI+L)^-1 at the root of a unit-mass tree."""
    tree=canonical(tree)

    @lru_cache(None)
    def go(t):
        f=z+sum(map(_q,(w for w,child in t)))
        for a,child in t:
            w=_q(a)
            H=go(child)
            f-=w*w*H/(1+w*H)
        return S.cancel(1/f)
    return go(tree)


def from_jets(n,jets):
    """Padé recovery for n known and fully visible nonzero modes."""
    a=tuple(map(_q,jets))
    if n<1 or not a or a[0]!=1:
        raise ValueError("invalid size or zeroth derivative")
    if n==1:
        return 1/z
    r=n-1
    if len(a)<2*r:
        raise ValueError("need derivatives through order 2n-3")
    m=[(-1)**j*a[j] for j in range(2*r)]
    m[0]-=S.Rational(1,n)
    H=S.Matrix(r,r,lambda i,j:m[i+j])
    q=H.inv()*S.Matrix([-m[i+r] for i in range(r)])
    d=[(-1)**(j+r)*q[j] for j in range(r)]+[S.Integer(1)]
    D=sum(d[j]*z**j for j in range(r+1))
    N=sum((-1)**j*m[j]*sum(d[k]*z**(k-j-1) for k in range(j+1,r+1))
          for j in range(r))
    return S.cancel(S.Rational(1,n)/z+N/D)


def _split(G,max_factors):
    N,D=map(lambda a:S.Poly(a,z,domain=S.QQ),S.fraction(S.cancel(G)))
    if N.degree()+1!=D.degree() or N.LC()!=D.LC() or D.eval(0)!=0 or D.diff().eval(0)==0:
        raise ValueError("not a normalized return with a simple stationary pole")
    n=S.cancel(D.diff().eval(0)/N.eval(0))
    if n.is_Integer is not True or n<1:
        raise ValueError("stationary mass not compatible with unit masses")
    if D.degree()!=n:
        raise ValueError("hidden or repeated modes: rational cyclic tool out of scope")
    if n==1:
        return 1,()
    poly,_=D.div(N)
    R=S.cancel(poly.as_expr()-1/G)
    N,D=map(lambda a:S.Poly(a,z,domain=S.QQ),S.fraction(R))
    N=N.mul_ground(1/D.LC())
    D=D.monic()
    if D.degree()!=n-1 or D.eval(0)==0 or N.degree()>=D.degree():
        raise ValueError("unexpected root response")
    _,f=D.factor_list()
    if any(e!=1 for P,e in f):
        raise ValueError("root response not square-free")
    if len(f)>max_factors:
        raise ValueError("too many factors for reference enumerator")
    parts=[]
    for P,e in f:
        P=P.monic()
        A=(N*S.invert(D.exquo(P),P)).rem(P)
        parts.append((A.as_expr()/P.as_expr(),P.degree()))
    assert S.cancel(sum(x for x,i in parts)-R)==0
    return int(n),tuple(parts)


def recover_rational(G,max_factors=12,max_solutions=64):
    """Enumerate consistent rational trees in the fully cyclic input domain.

    Refusal on exceeding resource caps is not a uniqueness or nonexistence
    certificate. All outputs are checked by exact forward multiplication.
    """
    G=S.cancel(G)

    @lru_cache(None)
    def go(G):
        n,parts=_split(G,max_factors)
        if n==1:
            return ((),)
        k=len(parts)
        allowed={}
        for q in range(1,1<<k):
            jj=[i for i in range(k) if q>>i&1]
            R=S.cancel(sum(parts[i][0] for i in jj))
            w=R.subs(z,0)
            mass=-S.diff(R,z).subs(z,0)
            if w.is_Rational is not True or w<=0 or mass!=sum(parts[i][1] for i in jj):
                continue
            A,D=map(lambda a:S.Poly(a,z,domain=S.QQ),S.fraction(R))
            if A.degree()+1!=D.degree() or A.LC()!=w*w*D.LC():
                continue
            H=S.cancel(R/(w*w-w*R))
            # For a feasible rational pinned branch all visible pole counts
            # are retained on rank-one unpinning at the cyclic root.
            NA,DE=map(lambda a:S.Poly(a,z,domain=S.QQ),S.fraction(H))
            if DE.degree()!=mass or DE.eval(0)!=0 or DE.diff().eval(0)==0:
                continue
            if DE.diff().eval(0)!=mass*NA.eval(0):
                continue
            allowed[q]=(_number(w),H)

        @lru_cache(None)
        def partitions(rem):
            if rem==0:
                return ((),)
            b=rem&-rem
            out=set()
            for q,(w,H) in allowed.items():
                if q&b and q&rem==q:
                    for tail in partitions(rem^q):
                        for branch in go(H):
                            out.add(tuple(sorted(tail+((w,branch),))))
                            if len(out)>max_solutions:
                                raise ValueError("solution cap exceeded")
            return tuple(sorted(out))
        return tuple(t for t in partitions((1<<k)-1) if size(t)==n and forward(t)==G)

    return go(G)


def invisible_pair():
    """Two nonisomorphic 31-point unit-mass trees with identical root return."""
    def make(ws):
        return canonical(tuple((w,tuple((Fraction(1,w),()) for _ in range(w*(7-w)-1)))
                               for w in ws))
    return make((1,4,4)),make((2,2,5))


def certify_mass_separation(tree,eps=Fraction(1,10**10),max_poles=14):
    """Rational intervals certify the real-competitor mass condition.

    A False answer is only 'not certified' (possibly enclosures too wide).
    Power-set verification on small graphs, not an efficient search method.
    """
    tree=canonical(tree)
    eps=_q(eps)
    if eps<=0:
        raise ValueError("use a positive isolating width")

    def mul(A,B):
        q=[x*y for x in A for y in B]
        return min(q),max(q)

    def val(P,X):
        y=(Fraction(0),Fraction(0))
        for b in map(_number,P.all_coeffs()):
            q,r=mul(y,X)
            y=q+b,r+b
        return y

    def groups(t):
        out=[]
        for u,C in t:
            w=_q(u)
            G=forward(C)
            R=S.cancel(w*w*G/(1+w*G))
            N,D=map(lambda a:S.Poly(a,z,domain=S.QQ),S.fraction(R))
            roots=D.intervals(eps=eps)
            if len(roots)!=size(C) or any(m!=1 or b>=0 for (a,b),m in roots):
                return None
            P=[]
            for (a,b),m in roots:
                X=(_number(a),_number(b))
                A=val(N,X)
                B=mul(val(D.diff(),X),mul(X,X))
                if B[0]<=0<=B[1]:
                    return None
                P.append((X,mul(A,(1/B[1],1/B[0]))))
            out.append(tuple(P))
        return out

    def go(t):
        G=groups(t)
        if G is None:
            return False
        X=[p for g in G for p,a in g]
        a=[a for g in G for p,a in g]
        if len(a)>max_poles:
            raise ValueError("too many poles for interval enumerator")
        X.sort()
        if any(p[1]>=q[0] for p,q in zip(X,X[1:])):
            return False
        idx=0
        masks=[]
        for g in G:
            masks.append(((1<<len(g))-1)<<idx)
            idx+=len(g)
        for k in range(1<<idx):
            if all((k&b) in (0,b) for b in masks):
                continue
            lo=sum(x for j,(x,y) in enumerate(a) if k>>j&1)
            hi=sum(y for j,(x,y) in enumerate(a) if k>>j&1)
            if -((-lo.numerator)//lo.denominator)<=hi.numerator//hi.denominator:
                return False
        return all(go(child) for w,child in t)
    return go(tree)
