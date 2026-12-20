"""Compact nonnegative-feature lift for stationary de-refresh.

For a feasible DNN-style certificate from pair_feature_refresh, output a
stationary deterministic-emission HMM with at most m*m states (at most m
per label), full original observation law, and P >= t * 1*pi. Optionally
supply per-label convex factorizations to keep only as many ghost states as
a certified nonnegative factorization of the shifted matrix requires.

    python compact_pair_refresh.py demo
    python compact_pair_refresh.py json data.json

JSON: triples, floors, t; optional ghosts [per label], blends [per label].
For a nondegenerate label, ghosts are nonnegative rows summing to its total
slack s_a, and blend rows (active feature order from active_features) express
each old normalized shifted row as a convex combination of ghosts.
For a zero-slack label, old feature list has one zero row. Exact rational
strings or integers. Requires pair_feature_refresh.py (stdlib otherwise).
"""
from fractions import Fraction as Q
from itertools import product
from argparse import ArgumentParser
import json
from pair_feature_refresh import prepare


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def active_features(B):
    d,G=B["slack"],B["shifted"]
    m=len(d)
    features=[]
    for a in range(m):
        s=sum(d[a])
        if not s:
            features.append(dict(keys=(None,),weights=(Q(1),),vectors=((Q(0),)*m,),slack=s))
            continue
        keys=tuple(j for j in range(m) if d[a][j])
        features.append(dict(keys=keys,weights=tuple(d[a][j]/s for j in keys),
                             vectors=tuple(tuple(x/d[a][j] for x in G[a][j]) for j in keys),slack=s))
    return tuple(features)


def _blends(features,ghosts,blends):
    m=len(features)
    if ghosts is None and blends is None:
        return tuple(F["vectors"] for F in features),tuple(
            tuple(tuple(Q(i==j) for j in range(len(F["keys"]))) for i in range(len(F["keys"])))
            for F in features)
    if ghosts is None or blends is None or len(ghosts)!=m or len(blends)!=m:
        raise ValueError("provide both complete arrays")
    X=tuple(tuple(tuple(map(Q,r)) for r in S) for S in ghosts)
    W=tuple(tuple(tuple(map(Q,r)) for r in S) for S in blends)
    for a,F in enumerate(features):
        if not X[a] or any(len(r)!=m or min(r)<0 or sum(r)!=F["slack"] for r in X[a]):
            raise ValueError("invalid ghost vectors")
        if len(W[a])!=len(F["keys"]) or any(len(r)!=len(X[a]) or min(r)<0 or sum(r)!=1 for r in W[a]):
            raise ValueError("invalid convex mixing weights")
        for old,w in zip(F["vectors"],W[a]):
            if tuple(dot(w,col) for col in zip(*X[a]))!=old:
                raise ValueError("convex factorization does not recover a shifted row")
    return X,W


def compact(triples,floors,t,ghosts=None,blends=None):
    B=prepare(triples,floors,t)
    t,p,mass,L,d=(B[k] for k in ("t","p","mass","floors","slack"))
    F=active_features(B)
    Z,W=_blends(F,ghosts,blends)
    m=len(F)
    S0=tuple((a,i) for a in range(m) for i in range(len(Z[a])))
    pi0=tuple(mass[a]*dot(F[a]["weights"],[r[i] for r in W[a]]) for a,i in S0)
    if sum(pi0)!=1:
        raise ArithmeticError("ghost weights lost mass")
    S=tuple(s for s,p in zip(S0,pi0) if p)
    pi=tuple(x for x in pi0 if x)
    destination=[]
    for b,j in S:
        average=dot(F[b]["weights"],[x[j] for x in W[b]])
        key={k:i for i,k in enumerate(F[b]["keys"])}
        destination.append((b,j,average,tuple(d[b][a]*W[b][key[a]][j] if a in key else Q(0)
                                               for a in range(m))))
    K=tuple(tuple((((L[a][b]*L[b][a]/p[a][b]-t)/(1-t),L[a][b]/(p[a][b]*(1-t))),
                    (L[b][a]/(p[a][b]*(1-t)),1/(p[a][b]*(1-t))))
                   for b in range(m)) for a in range(m))
    def row(a,i):
        def entry(b,a0,by_source):
            A=K[a][b]
            z=Z[a][i][b]
            x0=A[0][0]+z*A[1][0]
            x1=A[0][1]+z*A[1][1]
            return mass[b]*(x0*a0+x1*by_source[a])
        return tuple(entry(b,w,v) for b,j,w,v in destination)
    Qp=tuple(row(a,i) for a,i in S)
    n=len(pi)
    if any(sum(r)!=1 or min(r)<0 for r in Qp):
        raise ArithmeticError("compact residual transition is not stochastic")
    if any(sum(pi[i]*Qp[i][j] for i in range(n))!=q for j,q in enumerate(pi)):
        raise ArithmeticError("compact residual stationary weights failed")
    P=tuple(tuple((1-t)*x+t*v for x,v in zip(row,pi)) for row in Qp)
    return dict(P=P,residual=Qp,pi=pi,labels=tuple(a for a,i in S),states=S,
                t=t,certified_features=F)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("demo","json"))
    p.add_argument("file",nargs="?")
    a=p.parse_args()
    try:
        if a.mode=="demo" and a.file is None:
            from pair_feature_refresh import five_cycle_data
            R=compact(*five_cycle_data())
            out=dict(states=len(R["pi"]),floor=R["t"],
                     irreversible=any(R["pi"][i]*R["P"][i][j]!=R["pi"][j]*R["P"][j][i]
                                      for i,j in product(range(len(R["pi"])),repeat=2)))
        elif a.mode=="json" and a.file is not None:
            with open(a.file,encoding="utf-8") as fd:
                D=json.load(fd,parse_float=str)
            out=compact(D["triples"],D["floors"],D["t"],D.get("ghosts"),D.get("blends"))
        else:
            raise ValueError("use demo without a file or json with one file")
        print(json.dumps(out,default=str))
    except (ValueError,TypeError,KeyError,OSError,ArithmeticError) as e:
        p.error(str(e))


if __name__=="__main__":
    main()
