"""A295: adaptive active one-root reconstruction from exact rational curves.

Requires SymPy. Known labeled BFS control tree, absolute positive increases.
prepare returns the minimal extra rank-completion pairs in its linear model.
finish needs only those pair curves, using first-level increments together.
"""
from dataclasses import dataclass
from itertools import combinations
import sympy as sp


def _rat(x):
    e=sp.sympify(x)
    if e.has(sp.Float):
        raise ValueError("exact rational data required")
    return sp.cancel(e)


def _pq(e,z):
    p,q=sp.fraction(_rat(e))
    return sp.Poly(p,z,domain=sp.QQ),sp.Poly(q,z,domain=sp.QQ)


def _coeff(e,z,k):
    p,q=_pq(e,z)
    if p.is_zero or p.degree()-q.degree()+k<0:
        return sp.S.Zero
    if p.degree()-q.degree()+k>0:
        raise ValueError("unexpected high-frequency order")
    return p.LC()/q.LC()


def _root(e,z):
    p,q=_pq(e,z)
    if p.is_zero:
        return sp.S.Zero
    c=sp.sqrt(p.LC()/q.LC())
    if not c.is_Rational or c<=0:
        raise ValueError("not a rational square")
    def monic(P):
        d=P.degree()
        if d%2:
            raise ValueError("odd degree in rational square root")
        m=d//2
        P=P.monic()
        a=[sp.S.One]
        for j in range(1,m+1):
            a.append((P.nth(d-j)-sum(a[i]*a[j-i] for i in range(1,j)))/2)
        r=sp.Poly.from_list(a,z,domain=sp.QQ)
        if r*r!=P:
            raise ValueError("rational square root verification failed")
        return r.as_expr()
    return sp.cancel(c*monic(p)/monic(q))


def _orient(tree,n,root):
    adj=[[] for _ in range(n)]
    for i,(u,v) in enumerate(tree):
        if u not in range(n) or v not in range(n) or u==v:
            raise ValueError("labels must be 0..n-1")
        adj[u].append((v,i));adj[v].append((u,i))
    d={root:0}
    todo=[root]
    T=[None]*len(tree)
    for u in todo:
        for v,i in adj[u]:
            if v not in d:
                d[v]=d[u]+1
                T[i]=u,v
                todo.append(v)
    if len(todo)!=n:
        raise ValueError("not a spanning tree")
    return tuple(T),tuple(d[i] for i in range(n))


def _krylov_moments(f,z,n):
    p,q=_pq(f,z)
    d=q.degree()
    if not p.is_zero and p.degree()>=d:
        raise ValueError("improper root response column")
    terms=[]
    for k in range(n+1):
        j=d-k-1
        x=p.nth(j) if j>=0 else sp.S.Zero
        x-=sum(q.nth(d-i)*terms[k-i] for i in range(1,min(k,d)+1))
        terms.append(x/q.LC())
    return tuple((-1)**k*x for k,x in enumerate(terms))


def _row(v,w):
    return tuple(v[i]*w[i] if i==j else v[i]*w[j]+v[j]*w[i]
                 for i in range(v.rows) for j in range(i,v.rows))


@dataclass(frozen=True)
class Plan:
    z: object
    root: int
    b: object
    tree: tuple
    depth: tuple
    masses: tuple
    levels: tuple
    g: tuple
    f: tuple
    m0: object
    U: object
    BH: object
    invMH: object
    Y: object
    invMD: object
    vis: object
    dark_den: object
    scalar_dark: object
    rows: tuple
    targets: tuple
    needed: tuple


def prepare(z,baseline,tree,singles,root=0):
    """Each single item is (delta,b_delta) or (delta1,b1,delta2,b2)."""
    tree=tuple(tuple(e) for e in tree)
    n=len(tree)+1
    if n<2 or root not in range(n) or len(singles)!=n-1:
        raise ValueError("missing root or control data")
    T,depth=_orient(tree,n,root)
    b=_rat(baseline)
    if _coeff(b,z,1)!=1:
        raise ValueError("not a normalized root response")
    P=_pq(b,z)[1].monic()
    g,h2,levels=[],[],[]
    for item in singles:
        l=len(item)
        if l not in (2,4):
            raise ValueError("a single-edge item has one or two calibrated levels")
        d,u=map(_rat,item[:2])
        if not d.is_Rational or d<=0 or b==u:
            raise ValueError("uncalibrated or silent edge")
        levels.append(d)
        if l==2:
            Q=_pq(u,z)[1].monic()
            if P.degree()!=n or Q.degree()!=n:
                raise ValueError("one level only valid when both root denominators have full degree")
            ratio=_rat(Q.as_expr()/P.as_expr())
            g.append(_rat((ratio-1)/d))
            h2.append(_rat((b-u)*ratio/d))
        else:
            e,v=map(_rat,item[2:])
            if not e.is_Rational or e<=0 or e==d or b==v:
                raise ValueError("second level must be distinct, positive and visible")
            X,Y=d/(b-u),e/(b-v)
            intercept=_rat((e*X-d*Y)/(e-d))
            g.append(_rat((Y-X)/(e-d)/intercept))
            h2.append(_rat(1/intercept))
    e0=next(i for i,(u,v) in enumerate(T) if u==root)
    m0=1/_coeff(h2[e0],z,2)
    f=tuple(_root(x/m0,z) for x in h2)
    invm={root:1/m0}
    for i in sorted(range(n-1),key=lambda i:depth[T[i][0]]):
        u,v=T[i]
        invm[v]=_coeff(g[i],z,1)-invm[u]
        if invm[v]<=0:
            raise ValueError("nonpositive mass")
    masses=tuple(1/invm[i] for i in range(n))
    M=sp.diag(*masses)
    J=sp.zeros(n)
    J[root,0]=1
    for j,(u,v) in enumerate(T,1):
        J[u,j]=1;J[v,j]=-1
    v=(m0*J.T.inv()*sp.Matrix([b/m0,*f])).applyfunc(sp.cancel)
    F=sp.Matrix([_krylov_moments(x,z,n) for x in v])
    piv=F.rref()[1]
    r=len(piv)
    if piv!=tuple(range(r)) or F[:,0]!=J[:,0]:
        raise ValueError("inconsistent root Krylov recurrence")
    U=F[:,:r]
    invMH=(U.T*M*U).inv()
    BH=invMH*U.T*M*F[:,1:r+1]
    if U*BH!=F[:,1:r+1] or (U.T*M*U)*BH!=BH.T*(U.T*M*U):
        raise ValueError("visible action violates self-adjoint invariance")
    A=invMH*U.T*J[:,1:]
    E=M.inv()*J[:,1:]-U*A
    s=n-r
    if not s:
        return Plan(z,root,b,T,depth,masses,tuple(levels),tuple(g),f,m0,U,BH,invMH,
                    sp.zeros(n,0),sp.zeros(0,0),None,sp.Poly(1,z),None,(),(),())
    Y=sp.Matrix.hstack(*E.columnspace())
    if Y.cols!=s:
        raise ValueError("projected edges do not span the dark space")
    invMD=(Y.T*M*Y).inv()
    C=invMD*Y.T*M*E
    V=A.T*(U.T*M*U)*(z*sp.eye(r)+BH).inv(method="DM")*A
    v1=V.subs(z,1).applyfunc(sp.cancel)
    Dp=sp.Poly(1,z,domain=sp.QQ)
    for i,gi in enumerate(g):
        Dp=sp.lcm(Dp,_pq(gi-V[i,i],z)[1].monic())
    if not 1<=Dp.degree()<=s:
        raise ValueError("inconsistent invisible spectral support")
    if Dp.degree()==1:
        return Plan(z,root,b,T,depth,masses,tuple(levels),tuple(g),f,m0,U,BH,invMH,
                    Y,invMD,v1,Dp,Dp.nth(0),(),(),())
    rows=[_row(C[:,i],C[:,i]) for i in range(n-1)]
    targets=[_rat(g[i].subs(z,1)-v1[i,i]) for i in range(n-1)]
    if Dp.degree()==s:
        rows.append(tuple(invMD[i,j]*(1 if i==j else 2) for i in range(s) for j in range(i,s)))
        targets.append(Dp.diff().eval(1)/Dp.eval(1))
    rank=sp.Matrix(rows).rank()
    needed=[]
    for i,j in combinations(range(n-1),2):
        if rank==s*(s+1)//2:
            break
        row=_row(C[:,i],C[:,j])
        if sp.Matrix(rows+[row]).rank()>rank:
            rows.append(row)
            needed.append((i,j))
            rank+=1
    assert rank==s*(s+1)//2
    return Plan(z,root,b,T,depth,masses,tuple(levels),tuple(g),f,m0,U,BH,invMH,Y,invMD,
                v1,Dp,None,tuple(rows),tuple(targets),tuple(needed))


def finish(plan,joint=None):
    """Joint[(i,j)] is the single root curve with both first levels."""
    p=plan
    joint={} if joint is None else joint
    if set(joint)!=set(p.needed):
        raise ValueError("expected precisely the planned minimum linear-completion edge pairs")
    z=p.z
    s=p.Y.cols
    if p.scalar_dark is not None:
        BD=sp.eye(s)*p.scalar_dark
    elif s:
        ts=list(p.targets)
        for i,j in p.needed:
            A=p.g[i]+1/p.levels[i]
            B=p.g[j]+1/p.levels[j]
            h1=p.m0*p.f[i]**2
            h2=p.m0*p.f[j]**2
            prod=p.m0*p.f[i]*p.f[j]
            drop=_rat(p.b-joint[i,j])
            d=_rat(prod**2-drop*(B*h1+A*h2-drop*A*B))
            q=_rat((prod-_root(d,z))/drop)
            ts.append(_rat(q.subs(z,1)-p.vis[i,j]))
        sol,_=sp.Matrix(p.rows).gauss_jordan_solve(sp.Matrix(ts))
        R=sp.zeros(s)
        k=0
        for i in range(s):
            for j in range(i,s):
                R[i,j]=R[j,i]=sol[k]
                k+=1
        BD=(p.invMD*R).inv()-sp.eye(s)
    M=sp.diag(*p.masses)
    terms=p.U*p.BH*p.invMH*p.U.T
    if s:
        terms+=p.Y*BD*p.invMD*p.Y.T
    L=(M*terms*M).applyfunc(sp.cancel)
    if L!=L.T or L*sp.ones(L.rows,1)!=sp.zeros(L.rows,1):
        raise ValueError("not a physical Laplacian")
    found={}
    for i,j in combinations(range(L.rows),2):
        if L[i,j]>0:
            raise ValueError("negative conductance reconstructed")
        if L[i,j]:
            if abs(p.depth[i]-p.depth[j])>1:
                raise ValueError("reconstructed graph contradicts BFS depths")
            found[i,j]=-L[i,j]
    if any(tuple(sorted(e)) not in found for e in p.tree):
        raise ValueError("control tree not contained in reconstructed graph")
    return p.masses,found
