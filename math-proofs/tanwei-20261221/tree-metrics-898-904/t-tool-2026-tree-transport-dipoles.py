"""Exact diagnostics for non-cancelling transports on a finite weighted tree.

A427. Python standard library only. Edge lengths and signed masses are exact
rational numbers (prefer int, Fraction, or rational strings). Vertices can be
any hashable labels. No metric completion or optimization over unknown
weights. POSITIVE row-sum certificate is for nonnegative weights on these
fixed dipoles only; undecided is not a violation.
"""
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations


def tree_dipoles(edges, mass, root=None):
    """Return ([(source,sink,positive_mass), ...], active-distance dict)."""
    mass = {v: F(a) for v, a in mass.items() if F(a)}
    if sum(mass.values()) != 0 or not mass:
        raise ValueError("need a nonzero signed mass of total zero")
    adj = {}
    for u, v, d in edges:
        d = F(d)
        if u == v or d <= 0 or v in adj.get(u, {}):
            raise ValueError("need distinct simple edges of positive length")
        adj.setdefault(u, {})[v] = d
        adj.setdefault(v, {})[u] = d
    if not set(mass) <= adj.keys():
        raise ValueError("mass at a vertex outside the tree")
    root = next(iter(adj)) if root is None else root
    if root not in adj:
        raise ValueError("unknown root")
    order, par = [root], {root: root}
    for u in order:
        for v in adj[u]:
            if v != par[u]:
                if v in par:
                    raise ValueError("cycle")
                order.append(v)
                par[v] = u
    if len(order) != len(adj):
        raise ValueError("not connected")
    slots = {u: ([], []) for u in order}
    pairs = []
    for u in reversed(order):
        pos, neg = slots.pop(u)
        a = mass.get(u, 0)
        if a > 0:
            pos.append((u, a))
        if a < 0:
            neg.append((u, -a))
        while pos and neg:
            x, a = pos.pop()
            y, b = neg.pop()
            w = min(a, b)
            pairs.append((x, y, w))
            if a > w:
                pos.append((x, a-w))
            if b > w:
                neg.append((y, b-w))
        if u != root:
            slots[par[u]][0].extend(pos)
            slots[par[u]][1].extend(neg)
        elif pos or neg:
            raise ArithmeticError("balance failure")
    distances = {}
    active = set(mass)
    for start in mass:
        todo = [(start, start, F(0))]
        while todo:
            v, prv, d = todo.pop()
            if v in active:
                distances[start, v] = d
            todo.extend((w, v, d+h) for w, h in adj[v].items() if w != prv)
    return pairs, distances


def pair_gate(distance, first, second):
    """For geometrically coherent dipoles return (g,t,alpha,beta,gamma,delta).
    
    g is bridge length; t is common path length. Before overlap collapse,
    lengths are alpha+beta+t and gamma+delta+t. A ValueError can flag an
    opposing overlap or a quartet inconsistent with the model; a passing
    quartet does not validate that the entire distance input is a tree.
    """
    a, b = first[:2]
    c, d = second[:2]
    L, M = distance[a,b], distance[c,d]
    A, B, C, D = [F(distance[x,y]) for x,y in ((a,c),(a,d),(b,c),(b,d))]
    L, M = F(L), F(M)
    if A+D == B+C and B+C >= L+M:
        g, t = (B+C-L-M)/2, F(0)
    elif B+C == L+M and A+D <= L+M:
        g, t = F(0), (L+M-A-D)/2
    else:
        raise ValueError("opposite orientation on a shared edge, or bad quartet")
    alpha, gamma = (L+A-C)/2, (M+A-B)/2
    beta, delta = L-t-alpha, M-t-gamma
    if min(alpha, beta, gamma, delta) < 0 or (
         A,B,C,D) != (g+alpha+gamma,g+alpha+delta+t,
                      g+beta+gamma+t,g+beta+delta):
        raise ValueError("not a coherent tree quartet")
    return g, t, alpha, beta, gamma, delta


def kernel_matrix(distance, dipoles, transform):
    """Exact if transform is exact. Q=2*w^T K*w, diagonal K_ii=-f(L_i)."""
    y = [transform(distance[a,b]) for a,b,_ in dipoles]
    K = [[F(0)]*len(y) for _ in y]
    for i,x in enumerate(y):
        K[i][i] = -x
    for i,j in combinations(range(len(y)),2):
        a,b,_ = dipoles[i]
        c,d,_ = dipoles[j]
        K[i][j] = K[j][i] = (transform(distance[a,c])+
            transform(distance[b,d])-transform(distance[a,d])-
            transform(distance[b,c]))*F(1,2)
    return K


@lru_cache(maxsize=8192)
def power_box(value, exponent, bits=52):
    """Closed rational enclosure of value**exponent."""
    value, exponent = F(value), F(exponent)
    if value < 0 or exponent <= 0 or bits < 1:
        raise ValueError("expected nonnegative base, positive exponent and bits")
    if value in (0,1) or exponent.denominator == 1:
        x = value**exponent.numerator if value not in (0,1) else value
        return x,x
    m,n = exponent.numerator,exponent.denominator
    q = value**m
    step = 1<<bits
    target = q.numerator << (bits*n)
    div = q.denominator
    lo,hi = 0,step
    while pow(hi,n)*div < target:
        hi *= 2
    while hi-lo > 1:
        mid=(hi+lo)//2
        if pow(mid,n)*div < target:
            lo=mid
        else:
            hi=mid
    if pow(hi,n)*div == target:
        return F(hi,step),F(hi,step)
    return F(lo,step),F(hi,step)


def power_certificate(edges, mass, exponent, bits=52, scaling=None):
    """Enclose Q and majorize positive-only normalized interaction rows.

    Returns 'direct' interval, 'paths', 'positive' upper matrix and
    'row_cap'. Strictly negative direct upper certifies this weight.
    row_cap<1 certifies strictness throughout the nonnegative orthant of
    this path list. Tiny path lengths may require more bits; row_cap None
    means a required length lower enclosure was zero. Exponents in [1,2].
    """
    p = F(exponent)
    if not 1 <= p <= 2:
        raise ValueError("expected exponent in [1,2]")
    pairs,d = tree_dipoles(edges,mass)
    n = len(pairs)
    s = [F(1)]*n if scaling is None else list(map(F,scaling))
    if len(s) != n or min(s)<=0:
        raise ValueError("one positive scale per path")
    P = [[F(0)]*n for _ in pairs]
    lengths = [d[a,b] for a,b,w in pairs]
    low,high = F(0), F(0)
    for L,(_,_,w) in zip(lengths,pairs):
        a,b=power_box(L,p,bits)
        low-=2*b*w*w
        high-=2*a*w*w
    valid = True
    for i,j in combinations(range(n),2):
        a,b,u=pairs[i]
        c,e,v=pairs[j]
        x,y,z,t = [power_box(d[k,l],p,bits)
                   for k,l in ((a,c),(b,e),(a,e),(b,c))]
        L = x[0]+y[0]-z[1]-t[1]
        U = x[1]+y[1]-z[0]-t[0]
        low += 2*u*v*L
        high += 2*u*v*U
        h = power_box(lengths[i]*lengths[j],p/2,bits)[0]
        if h:
            P[i][j]=P[j][i]=max(F(0),U/(2*h))
        else:
            valid=False
    cap = max(sum(a*y for a,y in zip(row,s))/x for row,x in zip(P,s)) if valid else None
    return {"direct":(low,high),"paths":pairs,
            "positive":P if valid else None,"row_cap":cap}
