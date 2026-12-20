"""Exact sparse reversible HMM compiler from prescribed second-order triple factors.

Input slices[a] lists [positive weight, nonnegative probability vector r],
meaning D_a = sum(weight * r r^T); total weight is normalized. For each fixed
ray, merge exactly the labels whose conditional rows agree on its support.
Returns exact reversible transitions, stationary masses and emissions.
Zero pair masses are allowed; zero-mass labels must be removed upstream.
The input denotes the canonical order-at-most-two law with these triples.
No unknown CP factorization, model order inference or global minimization.

    python local_support_reversible.py demo
    python local_support_reversible.py compile factors.json
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json


def compile_local(slices, expected=None):
    """Return exact arrays, with each groups entry a tuple of source factor IDs."""
    m = len(slices)
    if m == 0 or any(not rows for rows in slices):
        raise ValueError("each label needs a positive-weight factor")
    raw = []
    for a, rows in enumerate(slices):
        for w, ray in rows:
            w, r = Q(w), tuple(map(Q, ray))
            if w <= 0 or len(r) != m or min(r) < 0 or sum(r) != 1:
                raise ValueError("need positive weights and nonnegative probability rays")
            raw.append((a,w,r))
    z = sum(w for a,w,r in raw)
    fine = tuple((a,w/z,r) for a,w,r in raw)
    D = [[[Q(0) for b in range(m)] for a in range(m)] for i in range(m)]
    for i,w,r in fine:
        support = [a for a in range(m) if r[a]]
        for a in support:
            for b in support:
                D[i][a][b] += w*r[a]*r[b]
    D = tuple(tuple(map(tuple, tab)) for tab in D)
    if expected is not None and D != tuple(tuple(tuple(map(Q,row)) for row in tab)
                                            for tab in expected):
        raise ValueError("factors do not match normalized triple table")
    p = tuple(tuple(sum(D[b][a]) for b in range(m)) for a in range(m))
    if any(p[a][b] != p[b][a] for a in range(m) for b in range(a)):
        raise ValueError("asymmetric pair masses")
    by_key = {}
    for s,(a,w,r) in enumerate(fine):
        support = [b for b in range(m) if r[b]]
        # Positive factor weight forces p[a][b]>0 on the ray support.
        key = (r,tuple(tuple(x/p[a][b] for x in D[b][a]) for b in support))
        by_key.setdefault(key,[]).append(s)
    groups = tuple(tuple(G) for G in by_key.values())
    def entry(a,r,b,v,t):
        return r[b]*v*t[a]/p[a][b] if p[a][b] else Q(0)
    P = []
    pi = []
    em = []
    for G in groups:
        a,w,r = fine[G[0]]
        line = tuple(entry(a,r,b,v,t) for b,v,t in fine)
        for s in G[1:]:
            c,_,_ = fine[s]
            if line != tuple(entry(c,r,b,v,t) for b,v,t in fine):
                raise ArithmeticError("local signature did not imply identical lifted rows")
        P.append(tuple(sum(line[s] for s in H) for H in groups))
        weight = sum(fine[s][1] for s in G)
        pi.append(weight)
        em.append(tuple(sum(fine[s][1] for s in G if fine[s][0] == i)/weight
                        for i in range(m)))
    return dict(P=tuple(P),pi=tuple(pi),emissions=tuple(em),triples=D,pairs=p,
                groups=groups,source_factors=len(fine),grouped_states=len(groups))


def positive_anchors(weights_and_columns):
    """Preserve each weighted Gram slice with fixed weights and all-positive columns.

    Input is [(positive rational weight, nonzero nonnegative column), ...],
    with at least one all-positive column. Columns need not sum to one.
    Output uses the same Gram weights, not probability-factor normalization.
    """
    rows = [(Q(w),tuple(map(Q,r))) for w,r in weights_and_columns]
    if not rows:
        raise ValueError("missing slice")
    d = len(rows[0][1])
    if d == 0 or any(w <= 0 or len(r) != d or min(r) < 0 or max(r) == 0 for w,r in rows):
        raise ValueError("invalid weighted Gram columns")
    ix = next((j for j,(_,r) in enumerate(rows) if min(r)>0), None)
    if ix is None:
        raise ValueError("no strictly positive anchor")
    A,u = rows[ix]
    for j,(B,v) in enumerate(rows):
        if j == ix or min(v) > 0:
            continue
        t = min(Q(1,2),Q(1,2)/(1+A*B),min(u)/(8*B*max(v)))
        z = 1+A*B*t*t
        c = (1-A*B*t*t)/z
        q = 2*t/z
        new_v = tuple(q*A*ui+c*vi for ui,vi in zip(u,v))
        u = tuple(c*ui-q*B*vi for ui,vi in zip(u,v))
        if min(u)<=0 or min(new_v)<=0:
            raise ArithmeticError("rational weighted rotation lost positivity")
        rows[j] = B,new_v
    rows[ix] = A,u
    return rows


def normalize_columns(weighted_columns):
    """Convert Gram columns to probability rays, exactly."""
    result=[]
    for w,v in weighted_columns:
        w,v=Q(w),tuple(map(Q,v))
        s=sum(v)
        if w<=0 or not v or min(v)<0 or s<=0:
            raise ValueError('invalid weighted Gram column')
        result.append((w*s*s,tuple(a/s for a in v)))
    return result


def demo():
    """One four-label tournament: minimum 12 sparse vs 14 strictly positive."""
    m=4
    arcs={(0,1),(1,2),(2,3),(3,0),(0,2),(1,3)}
    result=[]
    for a in range(m):
        support={a}|{b for j,b in arcs if j==a}
        u=tuple(Q(1,2) if j in support else Q(1) for j in range(m))
        result.append(normalize_columns([(1/sum(u),u)]+
                                       [(Q(1,2),tuple(Q(j==b) for j in range(m)))
                                        for b in sorted(support)]))
    return result


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("mode",choices=("demo","compile"))
    cli.add_argument("file",nargs="?")
    args = cli.parse_args()
    try:
        if args.mode=="demo":
            if args.file is not None:
                raise ValueError("demo takes no file")
            slices = demo()
        else:
            if args.file is None:
                raise ValueError("compile needs a JSON file")
            with open(args.file,encoding="utf-8") as handle:
                slices = json.load(handle,parse_float=str)
        print(json.dumps(compile_local(slices),default=str))
    except (ValueError,TypeError,OSError) as exc:
        cli.error(str(exc))


if __name__=="__main__":
    main()
