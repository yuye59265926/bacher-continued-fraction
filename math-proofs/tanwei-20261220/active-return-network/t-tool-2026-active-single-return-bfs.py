"""A294 exact active single-return reconstruction; requires SymPy.

Supply rational return resolvents of the same physical graph, first baseline,
then two calibrated single-edge increases per tree edge, and one simultaneous
first-level increase per unordered pair. The supplied tree must be BFS from
the root in the actual graph; no fitting from noise or control actuation.
"""
from dataclasses import dataclass
from itertools import combinations
import sympy as sp


def _expr(x):
    e=sp.sympify(x)
    if e.has(sp.Float):
        raise ValueError("use exact rational input")
    return sp.cancel(e)


def _pq(e,z):
    a,b=sp.fraction(_expr(e))
    return sp.Poly(a,z,domain=sp.QQ),sp.Poly(b,z,domain=sp.QQ)


def inf_coeff(e,z,k):
    """Finite coefficient lim_(z->+inf) z**k*e for rational exact e."""
    p,q=_pq(e,z)
    if p.is_zero:
        return sp.S.Zero
    delta=p.degree()-q.degree()+k
    if delta>0:
        raise ValueError("expected a finite high-frequency coefficient")
    return sp.S.Zero if delta<0 else p.LC()/q.LC()


def positive_rational_root(e,z):
    """Exact rational square root chosen positive at large real z."""
    p,q=_pq(e,z)
    if p.is_zero:
        return sp.S.Zero
    scale=p.LC()/q.LC()
    if scale<=0:
        raise ValueError("not a nonnegative rational square")
    c=sp.sqrt(scale)
    if not c.is_Rational:
        raise ValueError("square root outside rational input model")

    def monic_root(A):
        d=A.degree()
        if d%2:
            raise ValueError("odd polynomial degree in rational square root")
        m=d//2
        B=A.monic()
        coeff=[sp.S.One]
        for i in range(1,m+1):
            coeff.append((B.nth(2*m-i)-sum(coeff[j]*coeff[i-j] for j in range(1,i)))/2)
        out=sp.Poly.from_list(coeff,gens=z,domain=sp.QQ)
        if out*out!=B:
            raise ValueError("rational square root verification failed")
        return out.as_expr()

    return sp.cancel(c*monic_root(p)/monic_root(q))


@dataclass(frozen=True)
class Result:
    masses: tuple
    weights: dict
    directed_tree: tuple
    depth: tuple
    q: dict             # reconstructed transfer by controlled-edge index pair
    alternative: dict   # rejected algebraic branch; only pairs i<j
    diagnostics: dict  # BFS: depth and branch coefficients; visible tree: signs


def _orient(edges,root):
    n=len(edges)+1
    if n<2 or root not in range(n):
        raise ValueError("at least two labeled vertices and valid root required")
    adj=[[] for _ in range(n)]
    for i,(u,v) in enumerate(edges):
        if u not in range(n) or v not in range(n) or u==v:
            raise ValueError("edges must use vertices 0..n-1")
        adj[u].append((v,i))
        adj[v].append((u,i))
    depth={root:0}
    todo=[root]
    out=[None]*len(edges)
    for u in todo:
        for v,i in adj[u]:
            if v not in depth:
                depth[v]=depth[u]+1
                out[i]=(u,v)
                todo.append(v)
    if len(todo)!=n or any(e is None for e in out):
        raise ValueError("control edges must be a spanning tree")
    return tuple(out),tuple(depth[i] for i in range(n))


def _from_two(b,d1,b1,d2,b2):
    s1,s2=_expr(b-_expr(b1)),_expr(b-_expr(b2))
    if not s1 or not s2:
        raise ValueError("constant single experiment: visibility assumption failed")
    X,Y=sp.cancel(d1/s1),sp.cancel(d2/s2)
    intercept=sp.cancel((d2*X-d1*Y)/(d2-d1))
    slope=sp.cancel((Y-X)/(d2-d1))
    return sp.cancel(slope/intercept),sp.cancel(1/intercept)


def _common(z,baseline,tree,singles,root):
    tree=tuple(tuple(e) for e in tree)
    oriented,depth=_orient(tree,root)
    n=len(depth)
    b=_expr(baseline)
    if inf_coeff(b,z,1)!=1:
        raise ValueError("baseline is not a normalized return resolvent")
    pairs=tuple(combinations(range(n-1),2))
    if len(singles)!=n-1:
        raise ValueError("missing or unexpected experiment index")
    levels,second,g,h2=[],[],[],[]
    for d1,b1,d2,b2 in singles:
        d1,d2=_expr(d1),_expr(d2)
        if not d1.is_Rational or not d2.is_Rational or min(d1,d2)<=0 or d1==d2:
            raise ValueError("two distinct calibrated positive rational increments required")
        gi,hi2=_from_two(b,d1,b1,d2,b2)
        levels.append(d1)
        second.append(d2)
        g.append(gi)
        h2.append(hi2)
    r0=next(i for i,(u,v) in enumerate(oriented) if u==root)
    alpha=inf_coeff(h2[r0],z,2)
    if alpha<=0:
        raise ValueError("nonpositive root calibration")
    m0=1/alpha
    f=[positive_rational_root(y/m0,z) for y in h2]
    return tree,oriented,depth,n,b,pairs,levels,second,g,h2,r0,m0,f


def recover(z,baseline,tree,singles,joint,root=0):
    """BFS version: singles[i]=(d1,b1,d2,b2); joint uses both first levels."""
    tree,oriented,depth,n,b,pairs,levels,_,g,h2,_,m0,f=_common(z,baseline,tree,singles,root)
    if set(joint)!=set(pairs):
        raise ValueError("missing or unexpected joint index")
    q={(i,i):v for i,v in enumerate(g)}
    other={}
    diagnostics={}
    for i,j in pairs:
        A=g[i]+1/levels[i]
        B=g[j]+1/levels[j]
        delta=_expr(b-_expr(joint[i,j]))
        if not delta:
            raise ValueError("constant simultaneous experiment")
        P=sp.cancel(m0*f[i]*f[j])
        disc=sp.cancel(P**2-delta*(B*h2[i]+A*h2[j]-delta*A*B))
        s=positive_rational_root(disc,z)
        q[i,j]=sp.cancel((P-s)/delta)
        other[i,j]=sp.cancel((P+s)/delta)
        k=abs(depth[oriented[i][0]]-depth[oriented[j][0]])
        x,y=inf_coeff(q[i,j],z,k),inf_coeff(other[i,j],z,k)
        if x>0 or y<=0 or (k==0 and x!=0):
            raise ValueError("wrong high-frequency branch geometry")
        diagnostics[i,j]=(k,x,y)

    return _finish(z,b,tree,oriented,depth,n,g,m0,f,q,other,diagnostics,root,True)


def recover_visible(z,baseline,tree,singles,joint_two,root=0):
    """Any visible control tree: joint_two[i,j] is e_i level1, e_j levels1/2."""
    tree,oriented,depth,n,b,pairs,lev,sec,g,h2,r0,m0,f=_common(z,baseline,tree,singles,root)
    if set(joint_two)!=set(pairs):
        raise ValueError("missing or unexpected joint index")
    qhat={}
    for i,j in pairs:
        ref=_expr(singles[i][1])
        b1,b2=map(_expr,joint_two[i,j])
        k=sp.cancel(lev[i]/(1+lev[i]*g[i]))
        if b1==ref and b2==ref:
            qhat[i,j]=sp.cancel(f[j]/(k*f[i]))
        else:
            gp,hp2=_from_two(ref,lev[j],b1,sec[j],b2)
            square=sp.cancel((g[j]-gp)/k)
            value=sp.cancel((f[j]**2+k**2*f[i]**2*square-hp2/m0)/(2*k*f[i]*f[j]))
            if sp.cancel(value**2-square):
                raise ValueError("mixed square and signed transfer disagree")
            qhat[i,j]=value
    invmass={root:1/m0}
    for i in sorted(range(n-1),key=lambda i:depth[oriented[i][0]]):
        u,v=oriented[i]
        invmass[v]=inf_coeff(g[i],z,1)-invmass[u]
        if invmass[v]<=0:
            raise ValueError("invalid accumulated positive mass")
    line=[[] for _ in range(n-1)]
    for (i,j),v in qhat.items():
        u,s=oriented[i],oriented[j]
        ends=set(u)&set(s)
        if not ends:
            continue
        node,=ends
        stored=inf_coeff(v,z,1)
        actual=(1 if u.index(node)==s.index(node) else -1)*invmass[node]
        sign=stored/actual
        if sign not in (-1,1):
            raise ValueError("shared-endpoint cross coefficient inconsistent")
        line[i].append((j,sign))
        line[j].append((i,sign))
    sig={r0:1}
    todo=[r0]
    for u in todo:
        for v,t in line[u]:
            if v not in sig:
                sig[v]=sig[u]*t
                todo.append(v)
            elif sig[v]!=sig[u]*t:
                raise ValueError("inconsistent control-edge signs")
    if len(todo)!=n-1:
        raise ValueError("edge signs disconnected")
    q={(i,i):v for i,v in enumerate(g)}
    q.update({(i,j):sig[i]*sig[j]*v for (i,j),v in qhat.items()})
    f=[sig[i]*x for i,x in enumerate(f)]
    return _finish(z,b,tree,oriented,depth,n,g,m0,f,q,{},sig,root,False)


def _finish(z,b,tree,oriented,depth,n,g,m0,f,q,other,diagnostics,root,require_bfs):
    N=sp.zeros(n)
    N[0,0]=(b/m0).subs(z,1)
    for i,x in enumerate(f,1):
        N[0,i]=N[i,0]=x.subs(z,1)
    for (i,j),x in q.items():
        N[i+1,j+1]=N[j+1,i+1]=x.subs(z,1)
    J=sp.zeros(n)
    J[root,0]=1
    for i,(u,v) in enumerate(oriented,1):
        J[u,i],J[v,i]=1,-1
    S0=(J*N.inv()*J.T).applyfunc(sp.cancel) # W(1)^(-1)
    mass=tuple(sum(S0.row(i)) for i in range(n))
    if min(mass)<=0 or mass[root]!=m0 or any(S0[i,j]>0 for i in range(n) for j in range(i)):
        raise ValueError("reconstructed physical positivity failed")
    weights={(i,j):-S0[i,j] for i in range(n) for j in range(i+1,n) if S0[i,j]}
    if any(tuple(sorted(e)) not in weights for e in tree) or (require_bfs and any(
            abs(depth[i]-depth[j])>1 for i,j in weights)):
        raise ValueError("support contradicts stipulated control tree")
    for i,(u,v) in enumerate(oriented):
        if inf_coeff(g[i],z,1)!=1/mass[u]+1/mass[v]:
            raise ValueError("edge mass calibration inconsistent")
    return Result(mass,weights,oriented,depth,q,other,diagnostics)
