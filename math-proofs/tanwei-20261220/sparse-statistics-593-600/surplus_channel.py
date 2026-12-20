"""A119: uniform many-model erasure via surplus neutralization.

neutralizing_coefficients() is standalone (standard library only). The
coordinate-design and cyclic exact example routines use the companion
A118 erasure_channels.py in the same directory. Models and rational data
are known; no sample estimation or decoding of arbitrary latent draws.
"""
from fractions import Fraction as F


def neutralizing_coefficients(base, directions, surplus, cone_weights):
    """Return t_i>=0, sum<=1, with sum t_i(base+surplus_i*direction_i)=base.

    All coefficients/vectors are nonnegative, base is nonzero. cone_weights
    certify base=sum cone_weights_i*direction_i. A zero surplus (or zero
    direction) gives an exact cell directly. Fraction input/output.
    """
    base = tuple(F(x) for x in base)
    directions = tuple(tuple(F(x) for x in v) for v in directions)
    surplus, cone_weights = tuple(map(F,surplus)),tuple(map(F,cone_weights))
    n=len(directions)
    if (not base or not any(base) or min(base)<0 or n==0
        or not (len(surplus)==len(cone_weights)==n)
        or any(len(v)!=len(base) or min(v)<0 for v in directions)
        or min(surplus)<0 or min(cone_weights)<0):
        raise ValueError("nonnegative vectors and matching lengths required")
    if tuple(sum(w*v[j] for w,v in zip(cone_weights,directions))
             for j in range(len(base))) != base:
        raise ValueError("incorrect cone certificate")
    direct=next((i for i,(d,v) in enumerate(zip(surplus,directions))
                 if d==0 or not any(v)),None)
    if direct is not None:
        return tuple(F(i==direct) for i in range(n))
    r=tuple(c/d for c,d in zip(cone_weights,surplus))
    denom=1+sum(r)
    out=tuple(z/denom for z in r)
    assert sum(out)<=1
    assert tuple(sum(t*(base[j]+d*v[j])
                     for t,d,v in zip(out,surplus,directions))
                 for j in range(len(base)))==base
    return out


def from_one_coordinate_surplus(laws,k=None):
    """Uniform-label observation channel for known possibly overlapping laws.

    Default budget k=(m-1)q, q=max support. The channel success rate is
    exactly 1 over its actual number of small scope labels. For m=2 the
    A118 specialized binary bound is retained.
    """
    from erasure_channels import (ErasureChannel,_anchor,_prepare,binary_channel,
                                  isolate_cells,marginal,project_word)
    laws=_prepare(tuple(laws))
    m=len(laws)
    q=max(map(len,laws))
    if k is None:
        k=(m-1)*q
    if m==1:
        return ErasureChannel(((),),F(1),{},dict(laws[0]))
    if m==2:
        return binary_channel(*laws,k=k)
    union=tuple(dict.fromkeys(v for law in laws for v in law))
    whole=_anchor(union)
    if len(whole)<=k:
        primary={(0,project_word(v,whole)):(F(1),{v:F(1)}) for v in union}
        return ErasureChannel((whole,),F(1),primary,{None:F(1)})
    cells={v:[] for v in union}
    scopes=[]
    for h,law in enumerate(laws):
        other=tuple(dict.fromkeys(v for j,opp in enumerate(laws) if h!=j
                                  for v in opp))
        for scope, words in isolate_cells(law,other,k):
            tag=len(scopes)
            scopes.append(scope)
            tabs=[marginal(opp,scope) for opp in laws]
            for v in words:
                obs=project_word(v,scope)
                y=tuple(tab.get(obs,0) for tab in tabs)
                x=tuple(opp.get(v,0) for opp in laws)
                assert all(y[j]==x[j] for j in range(m) if j!=h)
                assert y[h]>=x[h]>0
                cells[v].append((h,(tag,obs),y[h]-x[h]))
    rows={}
    for v, info in cells.items():
        x=tuple(opp.get(v,0) for opp in laws)
        hlist=tuple(h for h,key,d in info)
        assert len(hlist)==len(set(hlist)) and set(hlist)=={h for h in range(m) if x[h]}
        directions=[tuple(int(j==h) for j in range(m)) for h in hlist]
        tt=neutralizing_coefficients(x,directions,
                                     [d for h,key,d in info], [x[h] for h in hlist])
        for (_,key,_),t in zip(info,tt):
            assert key not in rows
            rows[key]=(t,{v:F(1)})
    return ErasureChannel(tuple(scopes),F(1,len(scopes)),rows,{None:F(1)})


def ring_laws(m,q,delta=F(1,3)):
    """Cyclicly tagged mutually singular laws; coordinate 0 is the tag."""
    delta=F(delta)
    if m<2 or q<2 or not 0<delta<1:
        raise ValueError("m,q>=2 and 0<delta<1")
    r=q-1
    zero=(0,)*(m*r)
    laws=[]
    for h in range(m):
        law={(h,)+zero:1-delta}
        group=(h+1)%m
        for u in range(group*r,(group+1)*r):
            law[(group,)+zero[:u]+(1,)+zero[u+1:]]=delta/r
        laws.append(law)
    return tuple(laws)


def ring_survival(m,q,k,delta=F(1,3)):
    """Exact optimum nonadaptive survival on ring_laws at scope width k."""
    delta=F(delta)
    if m<2 or q<2 or k<0 or not 0<delta<1:
        raise ValueError("m,q>=2, k>=0 and 0<delta<1")
    r=q-1
    no=delta*min(k,m*r)/r
    if k==0:
        return (F(0),False)
    ell=min(k-1,m*r)
    yes=(1-delta)*(ell//r)+delta*ell/r
    val,tag=max((no,False),(yes,True))
    return val/m,tag


def ring_channel(m,q,k,delta=F(1,3)):
    """Attain ring_survival by averaging the best scope around the cycle."""
    from erasure_channels import (ErasureChannel,marginal)
    laws=ring_laws(m,q,delta)
    eta,use_tag=ring_survival(m,q,k,delta)
    r=q-1
    ell=min(k-int(use_tag),m*r)
    scopes=[]
    primary={}
    for shift in range(m):
        s=tuple(sorted(1+((u//r+shift)%m)*r+(u%r) for u in range(ell)))
        if use_tag:
            s=(0,)+s
        scopes.append(s)
        observed={}
        for h,p in enumerate(laws):
            for z in marginal(p,s):
                observed[z]=h if z not in observed else None
        for z,h in observed.items():
            if h is not None:
                primary[shift,z]=(F(1),laws[h])
    return ErasureChannel(tuple(scopes),eta,primary,{None:F(1)})


def ring_adaptive_word(m,q,read):
    """Recover the actual ring-family word using q adaptive coordinates."""
    r=q-1
    tag=read(0)
    if not (isinstance(tag,int) and 0<=tag<m):
        raise ValueError("unknown ring tag")
    out=[0]*(m*r+1)
    out[0]=tag
    for j in range(1+tag*r,1+(tag+1)*r):
        out[j]=read(j)
    return tuple(out)
