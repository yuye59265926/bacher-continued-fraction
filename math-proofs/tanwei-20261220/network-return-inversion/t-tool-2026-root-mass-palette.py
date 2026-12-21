"""A284. Endpoint path realizations and finite-mass-palette tree inverse.

Path construction is exact Fraction arithmetic from complete visible moments.
Palette search uses SymPy polynomials over QQ and only rational weights;
the generic theorem about real weights is a separate mathematical statement.
"""
from fractions import Fraction as F
from functools import lru_cache


def return_jets(n,edges,masses,root,K):
    """Independent sparse jets, with physical rates w/m_v."""
    m=tuple(map(F,masses))
    E=tuple((i,j,F(w)) for i,j,w in edges)
    if (n<1 or len(m)!=n or min(m)<=0 or not 0<=root<n or K<0 or
        any(not 0<=i<n or not 0<=j<n or i==j or w<=0 for i,j,w in E)):
        raise ValueError("invalid graph data")
    x=[F(i==root) for i in range(n)]
    out=[x[root]]
    for k in range(K):
        y=[F(0)]*n
        for i,j,w in E:
            b=w*(x[i]-x[j])
            y[i]-=b/m[i]
            y[j]+=b/m[j]
        x=y
        out.append(x[root])
    return tuple(out)


def _inner(a,b,mu):
    return sum(x*y*mu[i+j] for i,x in enumerate(a) for j,y in enumerate(b))


def path_from_jets(p,jets,root_mass=1,verify=True):
    """Return (mass vector, edge weights) of the p-state endpoint realization.

    Need 0..2p-2 derivatives and p actual visible poles including zero.
    On arbitrary finite data this verifies against supplied jets, not a
    guarantee of agreement with unobserved measurements.
    """
    g=tuple(map(F,jets))
    m0=F(root_mass)
    if p<1 or m0<=0 or len(g)<2*p-1 or g[0]!=1:
        raise ValueError("invalid mass, pole count or insufficient jets")
    mu=tuple((-1)**j*x for j,x in enumerate(g))
    ortho=[]
    for k in range(p):
        P=[F(0)]*k+[F(1)]
        for Q,h in ortho:
            a=_inner(P,Q,mu)/h
            for j,x in enumerate(Q):
                P[j]-=a*x
        h=_inner(P,P,mu)
        if h<=0:
            raise ValueError("not a positive visible moment functional")
        ortho.append((tuple(P),h))
    masses=tuple(m0*P[0]**2/h for P,h in ortho)
    weights=tuple(-m0*P[0]*Q[0]/h for (P,h),(Q,j) in zip(ortho,ortho[1:]))
    if min(masses)<=0 or any(w<=0 for w in weights):
        raise ValueError("zero is not a positive ground state of the path")
    if verify and return_jets(p,tuple((i,i+1,w) for i,w in enumerate(weights)),
                              masses,0,len(g)-1)!=g:
        raise ValueError("path does not agree with all given jets")
    return masses,weights


def exact_equal(n1,E1,m1,r1,n2,E2,m2,r2):
    """Finite exact test for equality of these two rational return functions."""
    K=n1+n2-1
    return return_jets(n1,E1,m1,r1,K)==return_jets(n2,E2,m2,r2,K)


def canonical(tree):
    """Tree is (mass, tuple((positive edge weight, child tree), ...))."""
    m,B=tree
    m=F(m)
    C=tuple(sorted((F(w),canonical(t)) for w,t in B))
    if m<=0 or any(w<=0 for w,t in C):
        raise ValueError("positive weights and masses required")
    return m,C


def order(tree):
    return 1+sum(order(C) for w,C in tree[1])


def forward(tree):
    """Root resolvent as a SymPy rational function over QQ."""
    import sympy as S
    z=S.Symbol('z')
    def go(t):
        m,C=t
        f=z+S.Rational(sum(w for w,B in C)/m)
        for w,B in C:
            H=go(B)
            b=S.Rational(w/B[0])
            f-=S.Rational(w*w/(m*B[0]))*H/(1+b*H)
        return S.cancel(1/f)
    return go(canonical(tree))


def palette_rational(G,n,palette,root_masses=None,max_factors=12,max_solutions=64):
    """Exact rational candidates only, cyclic inputs only; refuses on caps."""
    import sympy as S
    z=S.Symbol('z')
    QQ=S.QQ
    palette=tuple(sorted(set(map(F,palette))))
    roots=palette if root_masses is None else tuple(map(F,root_masses))
    if n<1 or not palette or min(palette)<=0 or any(r not in palette for r in roots):
        raise ValueError("invalid vertex count or palette")

    def P(a):
        return S.Poly(a,z,domain=QQ)

    def frac(x):
        a,b=x.as_numer_denom()
        return F(int(a),int(b))

    @lru_cache(None)
    def go(G,n,m):
        N,D=map(P,S.fraction(G))
        if D.degree()!=n or N.degree()+1!=n or D.LC()!=N.LC() or D.eval(0)!=0 or D.diff().eval(0)==0:
            return ()
        if n==1:
            return ((m,()),) if G==1/z else ()
        q,_=D.div(N)
        R=S.cancel(q.as_expr()-1/G)
        A,B=map(P,S.fraction(R))
        if B.degree()!=n-1 or A.degree()>=B.degree() or B.eval(0)==0:
            return ()
        A=A.mul_ground(1/B.LC())
        B=B.monic()
        _,fs=B.factor_list()
        if any(e!=1 for C,e in fs):
            return ()
        if len(fs)>max_factors:
            raise ValueError("factor cap; no uniqueness conclusion")
        buckets=[]
        for C,e in fs:
            C=C.monic()
            N=(A*S.invert(B.exquo(C),C)).rem(C)
            buckets.append((N.as_expr()/C.as_expr(),C.degree()))
        k=len(buckets)
        opts={}
        for Q in range(1,1<<k):
            J=[i for i in range(k) if Q>>i&1]
            U=S.cancel(sum(buckets[i][0] for i in J))
            d=sum(buckets[i][1] for i in J)
            p,q=map(P,S.fraction(U))
            a=U.subs(z,0)
            if a<=0 or p.degree()+1!=q.degree():
                continue
            b=p.LC()/q.LC()
            mass=m*frac(a*a/b)
            if mass not in palette:
                continue
            w=m*frac(a)
            H=S.cancel(U/(b-S.Rational(w/mass)*U))
            p,q=map(P,S.fraction(H))
            V=-S.diff(U,z).subs(z,0)
            if q.eval(0)!=0 or V<=0 or q.diff().eval(0)*S.Rational(mass)!=p.eval(0)*S.Rational(m)*V:
                continue
            opts[Q]=(w,H,d,mass)

        @lru_cache(None)
        def combs(mask):
            if not mask:
                return ((),)
            a=mask&-mask
            W=set()
            for Q,(w,H,d,mass) in opts.items():
                if Q&a and (Q&mask)==Q:
                    for c in go(H,d,mass):
                        for b in combs(mask^Q):
                            W.add(tuple(sorted(b+((w,c),))))
                            if len(W)>max_solutions:
                                raise ValueError("solution cap; no uniqueness conclusion")
            return tuple(sorted(W))
        return tuple((m,C) for C in combs((1<<k)-1) if forward((m,C))==G)
    out={u for r in roots for u in go(S.cancel(G),n,r)}
    return tuple(sorted(out))


def return_resolvent(p,jets):
    """p visible poles including zero; sufficient derivatives 0..2p-2."""
    import sympy as S
    z=S.Symbol('z')
    a=tuple(S.Rational(F(x)) for x in jets)
    if p<1 or not a or a[0]!=1 or len(a)<2*p-1:
        raise ValueError("invalid zeroth moment, pole count or order")
    if p==1:
        return 1/z
    r=p-1
    b=tuple((-1)**(j+1)*a[j+1] for j in range(2*r))
    H=S.Matrix(r,r,lambda i,j:b[i+j])
    q=H.inv()*S.Matrix([-b[i+r] for i in range(r)])
    d=[(-1)**(j+r)*q[j] for j in range(r)]+[S.Integer(1)]
    D=sum(d[j]*z**j for j in range(r+1))
    N=sum((-1)**j*b[j]*sum(d[k]*z**(k-j-1) for k in range(j+1,r+1))
          for j in range(r))
    return S.cancel((1-N/D)/z)
