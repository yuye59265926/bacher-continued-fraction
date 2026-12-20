"""A118: explicit erasure simulation from small-coordinate observations.

The models are known probability dictionaries on tuple words. The random
scope ID is part of the observed message, chosen uniformly independently
of the model. Non-erasure output has the same law as a full observation,
not necessarily the original sampled word. None is the erasure symbol.
Use Fraction weights for exact arithmetic. Standard library only.
"""
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as F


def project_word(word, scope):
    return tuple(word[j] for j in scope)


def marginal(law, scope):
    out = defaultdict(F)
    for v, p in law.items():
        out[project_word(v, scope)] += p
    return out


def _prepare(laws):
    if not laws:
        raise ValueError("at least one model is required")
    clean = []
    for law in laws:
        a = {v: F(p) for v, p in law.items() if p}
        if not a or sum(a.values()) != 1 or any(p < 0 for p in a.values()):
            raise ValueError("models must be normalized nonnegative laws")
        clean.append(a)
    if len({len(v) for a in clean for v in a}) != 1:
        raise ValueError("all models must use the same coordinate indices")
    return tuple(clean)


def _anchor(words):
    scope = []
    while True:
        seen = {}
        for v in words:
            z = project_word(v, scope)
            if z in seen:
                scope.append(next(j for j,x in enumerate(v) if x != seen[z][j]))
                break
            seen[z] = v
        else:
            return tuple(sorted(scope))


def _flag(u, v):
    return next(j for j,x in enumerate(u) if x != v[j])


def isolate_cells(target, opponent, k):
    """Return small scopes with designated target tuples.

    Within each scope's designated targets, projections are distinct.
    In an opponent list, only a target word itself may share its cell.
    The grouping works for any k >= number of opponent words.
    """
    target, opponent = tuple(target), tuple(opponent)
    if not target:
        return ()
    if len(set(target)) != len(target) or len(set(opponent)) != len(opponent):
        raise ValueError("each word list must be distinct")
    if k < len(opponent):
        raise ValueError("coordinate budget smaller than opponent count")
    b = len(opponent)
    n = len(target)
    opts = []
    for h, threshold in ((1,b),(2,(2*b+2)//3),(3,(b+1)//2)):
        g = k-threshold+1
        opts.append((h*((n+g-1)//g), -g, h))
    _, ng, pack_bound = min(opts)
    g = -ng
    out = []

    def push(s, targets):
        s = tuple(sorted(s))
        projs = [project_word(v,s) for v in targets]
        assert len(s) <= k and len(set(projs)) == len(targets)
        back = dict(zip(projs,targets))
        assert all(back.get(project_word(u,s),u)==u for u in opponent)
        out.append((s,tuple(targets)))

    for start in range(0,n,g):
        before = len(out)
        words = target[start:start+g]
        a = _anchor(words)
        budget = k-len(a)
        rev = {project_word(v,a):v for v in words}
        slots = {v:[] for v in words}
        for u in opponent:
            v = rev.get(project_word(u,a))
            if v is not None and v != u:
                slots[v].append(_flag(v,u))
        large = [v for v in words if len(slots[v]) > budget]
        if large:
            assert len(large)==1
            v = large[0]
            push({_flag(v,u) for u in opponent if u != v},[v])
            rest = [u for u in words if u != v]
            if rest:
                push(set(a)|{j for u in rest for j in slots[u]},rest)
        else:
            bins = []
            for v in sorted(words,key=lambda u:len(slots[u]),reverse=True):
                size = len(slots[v])
                for i,(weight,group) in enumerate(bins):
                    if weight+size <= budget:
                        bins[i]=(weight+size,group+[v])
                        break
                else:
                    bins.append((size,[v]))
            for _,group in bins:
                push(set(a)|{j for u in group for j in slots[u]},group)
        assert len(out)-before <= pack_bound
    return tuple(out)


@dataclass
class ErasureChannel:
    scopes: tuple
    success: F
    primary: dict
    fallback: dict

    def row(self, scope_id, observed_word):
        """A stochastic output row for the flagged projected observation."""
        one = self.primary.get((scope_id,observed_word))
        if one is None:
            return dict(self.fallback)
        accept, out = one
        res = {v:(1-accept)*p for v,p in self.fallback.items() if accept<1 and p}
        for v,p in out.items():
            res[v]=res.get(v,0)+accept*p
        return res

    def apply(self, law):
        """Exact pushforward of a model through uniform scope draw and row()."""
        result = defaultdict(F)
        alpha = F(1,len(self.scopes))
        for i,s in enumerate(self.scopes):
            for obs,m in marginal(law,s).items():
                for dest,p in self.row(i,obs).items():
                    result[dest] += alpha*m*p
        return {v:p for v,p in result.items() if p}


def binary_channel(p,q,k=None):
    """Construct a model-independent channel for two known models.

    Default budget is max support size q. At most 12 small scopes; the
    success probability is the exact reciprocal of the actual count.
    """
    p,q = _prepare((p,q))
    if k is None:
        k = max(len(p),len(q))
    if p==q:
        return ErasureChannel(((),),F(1),{},dict(p))
    full=_anchor(tuple(dict.fromkeys(tuple(p)+tuple(q))))
    if len(full)<=k:
        primary={(0,project_word(v,full)):(F(1),{v:F(1)})
                 for v in set(p)|set(q)}
        return ErasureChannel((full,),F(1),primary,{None:F(1)})
    pos=tuple(v for v in p if p[v]>q.get(v,0))
    neg=tuple(v for v in q if q[v]>p.get(v,0))
    sigs = isolate_cells(pos,q,k)+isolate_cells(neg,p,k)
    scopes = tuple(s for s,vs in sigs)
    alpha=F(1,len(scopes))
    assigned_p, assigned_q, primary = {},{},{}
    for i,(s,vs) in enumerate(sigs):
        pp,qq=marginal(p,s),marginal(q,s)
        for v in vs:
            obs=project_word(v,s)
            a,b=pp.get(obs,0),qq.get(obs,0)
            x,y=p.get(v,0),q.get(v,0)
            if x>y:
                assert a>=x and b==y
            else:
                assert b>=y and a==x
            rho=F(x-y,a-b)
            assert 0<rho<=1
            primary[i,obs]=(rho,{v:F(1)})
            assigned_p[v]=alpha*rho*a
            assigned_q[v]=alpha*rho*b
    deficits = {}
    for v in set(p)|set(q):
        d=alpha*p.get(v,0)-assigned_p.get(v,0)
        assert d>=0 and d==alpha*q.get(v,0)-assigned_q.get(v,0)
        if d:
            deficits[v]=d
    remainder = (1-alpha)+sum(deficits.values())
    if remainder:
        fallback={v:d/remainder for v,d in deficits.items()}
        if alpha<1:
            fallback[None]=(1-alpha)/remainder
    else:
        # Impossible on either supplied model; define a row anyway.
        fallback={None:F(1)}
    return ErasureChannel(scopes,alpha,primary,fallback)


def singular_channel(laws,k=None):
    """Exact erasure simulation for multiple pairwise disjoint supports.

    Default budget (m-1)q for m models and q=max support size. With m>=3,
    at most 3m scopes. The channel uses only the observed flagged word.
    """
    laws = _prepare(tuple(laws))
    m=len(laws)
    if m==1:
        return ErasureChannel(((),),F(1),{},dict(laws[0]))
    largest=max(map(len,laws))
    if k is None:
        k=(m-1)*largest
    union=set()
    for law in laws:
        if union.intersection(law):
            raise ValueError("models must have pairwise disjoint supports")
        union.update(law)
    sigs=[]
    for i,law in enumerate(laws):
        opponents=tuple(v for j,other in enumerate(laws) if i!=j for v in other)
        sigs.extend((s,vs,i) for s,vs in isolate_cells(law,opponents,k))
    alpha=F(1,len(sigs))
    hit=[F(0)]*m
    triggers={}
    for tag,(s,vs,i) in enumerate(sigs):
        marg=marginal(laws[i],s)
        for v in vs:
            z=project_word(v,s)
            assert all(project_word(w,s)!=z for j,other in enumerate(laws)
                       if j!=i for w in other)
            triggers[tag,z]=i
            hit[i]+=alpha*marg[z]
    assert all(h>=alpha for h in hit)
    return ErasureChannel(tuple(s for s,vs,i in sigs),alpha,
                          {msg:(alpha/hit[i],laws[i]) for msg,i in triggers.items()},
                          {None:F(1)})


def positive_channel(laws,k=None):
    """Guaranteed positive-rate channel for arbitrary known m-model families.

    Default budget is the sharp worst-case (m-1)q. If a smaller budget is
    specified, this construction may fail even when a different design works.
    The guaranteed positive rate can depend on the model probabilities.
    """
    laws=_prepare(tuple(laws))
    m=len(laws)
    q=max(map(len,laws))
    if k is None:
        k=(m-1)*q
    union=tuple(dict.fromkeys(v for law in laws for v in law))
    full=_anchor(union)
    if len(full)<=k:
        primary={(0,project_word(v,full)):(F(1),{v:F(1)}) for v in union}
        return ErasureChannel((full,),F(1),primary,{None:F(1)})
    scopes=[]
    exclusive=[]
    hits=[]
    for i,law in enumerate(laws):
        opponents=tuple(dict.fromkeys(v for j,other in enumerate(laws)
                                      if i!=j for v in other))
        enemies=set(opponents)
        choices=[v for v in law if v not in enemies]
        if not choices:
            raise ValueError("this small budget did not find an exact anchor")
        v=max(choices,key=law.get)
        s=tuple(sorted({_flag(v,u) for u in opponents}))
        if len(s)>k:
            raise ValueError("this small budget did not find all axis cells")
        obs=project_word(v,s)
        scopes.append(s)
        exclusive.append(obs)
        hits.append(marginal(law,s)[obs]/m)
    eta=min(hits)
    rows={(i,z):(eta/hits[i],laws[i]) for i,z in enumerate(exclusive)}
    return ErasureChannel(tuple(scopes),eta,rows,{None:F(1)})


def central_obstruction(m,q):
    """m mutually singular q-sparse laws requiring >=(m-1)q coordinates."""
    if m<2 or q<1:
        raise ValueError("m>=2 and q>=1")
    d=(m-1)*q
    zero=(0,)*d
    laws=[{zero:F(1)}]
    for i in range(m-1):
        laws.append({zero[:j]+(1,)+zero[j+1:]:F(1,q)
                     for j in range(i*q,(i+1)*q)})
    return tuple(laws)


def binary_extreme_scopes(p,q,k):
    """Exhaustive exact positive-rate feasibility for two known models.

    Return {extreme posterior: (smallest scope found, pure observed word)}
    for the endpoints that occur in a <=k-coordinate cell. Both endpoints
    (or the sole endpoint for identical models) are necessary and sufficient.
    This exact search can be exponential in ambient dimension and budget.
    """
    from itertools import combinations
    p,q=_prepare((p,q))
    if k<0:
        raise ValueError("k>=0 is required")
    d=len(next(iter(p)))
    vertices={v:p.get(v,0)/(p.get(v,0)+q.get(v,0)) for v in set(p)|set(q)}
    want={min(vertices.values()),max(vertices.values())}
    seen={}
    for j in range(min(k,d)+1):
        for s in combinations(range(d),j):
            ratios={}
            for row,t in vertices.items():
                z=project_word(row,s)
                if z not in ratios:
                    ratios[z]=t
                elif ratios[z]!=t:
                    ratios[z]=None
            for z,t in ratios.items():
                if t in want and t not in seen:
                    seen[t]=(s,z)
            if len(seen)==len(want):
                return seen
    return seen
