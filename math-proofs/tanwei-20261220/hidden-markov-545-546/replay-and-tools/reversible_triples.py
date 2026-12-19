"""Exact reversible second-order HMM compiler from supplied CP factors.

Input factors[a][r][i] is factor vector r of the triple slice with
middle symbol a: D_a=sum_r z z^T. Compile only after checking symmetric
pair marginals. Factors are rational (JSON string fractions permitted).
Does not find an unknown factorization or minimize CP rank.

    python reversible_triples.py example
    python reversible_triples.py compile factors.json --strictify
    python reversible_triples.py obstruct slice.json edges.json
The obstruction checks a triangle-free graph copositive certificate,
not generic copositivity. Vertices are 0-based.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
import json


def _pd(A):
    B=[list(row) for row in A]
    for i in range(len(B)):
        p=B[i][i]
        if p<=0:
            return False
        for j in range(i+1,len(B)):
            for k in range(i+1,len(B)):
                B[j][k]-=B[j][i]*B[i][k]/p
    return True


def strictify(vectors):
    """Make all columns positive by rational rotations if one is positive."""
    V=[tuple(map(Q,v)) for v in vectors]
    if not V or not V[0] or any(len(v)!=len(V[0]) or min(v)<0 or not sum(v) for v in V):
        raise ValueError("factors must be nonzero nonnegative vectors")
    a=next((i for i,v in enumerate(V) if min(v)>0),None)
    if a is None:
        raise ValueError("strictify needs one positive anchor factor")
    # One fixed small rational angle avoids recursively growing denominators.
    todo=[j for j in range(len(V)) if min(V[j])==0]
    if not todo:
        return V
    t=min(Q(1,4),min(V[a])/(16*len(todo)*max(map(max,V))))
    c,s=(1-t*t)/(1+t*t),2*t/(1+t*t)
    for j in todo:
        u,v=V[a],V[j]
        V[a]=tuple(c*x-s*y for x,y in zip(u,v))
        V[j]=tuple(s*x+c*y for x,y in zip(u,v))
    return V


def compile_model(factors,make_strict=False,expected=None):
    m=len(factors)
    fs=[]
    for vecs in factors:
        rows=[tuple(map(Q,z)) for z in vecs]
        if not rows or any(len(z)!=m or min(z)<0 or not sum(z) for z in rows):
            raise ValueError("give at least one nonzero nonnegative factor for every label")
        fs.append(strictify(rows) if make_strict else rows)
    if not m:
        raise ValueError("empty alphabet")
    mass=sum(sum(z)**2 for rows in fs for z in rows)
    D=tuple(tuple(tuple(sum(z[i]*z[j] for z in rows)/mass for j in range(m))
                   for i in range(m)) for rows in fs)
    if expected is not None and D!=tuple(tuple(tuple(map(Q,row)) for row in d) for d in expected):
        raise ValueError("factor Gram matrices do not match the supplied normalized table")
    p=tuple(tuple(sum(D[a][i][b] for i in range(m)) for b in range(m)) for a in range(m))
    if any(p[a][b]!=p[b][a] for a,b in combinations(range(m),2)):
        raise ValueError("inconsistent pair marginal: not symmetric")
    labels=tuple(a for a,rows in enumerate(fs) for z in rows)
    V=tuple(z for rows in fs for z in rows)
    w=tuple(map(sum,V))
    pi=tuple(x*x/mass for x in w)
    pair_flow=tuple(tuple(w[s]*z[b]/mass for b in range(m)) for s,z in enumerate(V))
    P=tuple(tuple(pair_flow[s][b]*pair_flow[t][a]/(p[a][b]*pi[s]) if p[a][b] else Q(0)
                  for t,b in enumerate(labels)) for s,a in enumerate(labels))
    return dict(P=P,pi=pi,labels=labels,triples=D,pairs=p,
                positive_hidden=all(x>0 for row in P for x in row))


def triangle_free_obstruction(D,edges):
    D=tuple(tuple(map(Q,row)) for row in D)
    n=len(D)
    if not D or any(len(row)!=n or min(row)<0 for row in D):
        raise ValueError("need a square nonnegative table")
    if any(D[i][j]!=D[j][i] for i,j in combinations(range(n),2)):
        raise ValueError("need a symmetric table")
    E=set()
    for i,j in edges:
        if not 0<=i<n or not 0<=j<n or i==j:
            raise ValueError("bad edge")
        E.add(tuple(sorted((i,j))))
    if any(all(e in E for e in combinations(t,2)) for t in combinations(range(n),3)):
        raise ValueError("graph must be triangle-free for this certificate")
    # H=all ones minus 2 on oriented edges. x^THx>=0 for x>=0.
    pairing=sum(map(sum,D))-4*sum(D[i][j] for i,j in E)
    verdict=("no reversible representation" if pairing<0 else
             "no strictly positive reversible transition" if pairing==0 and _pd(D) else
             "no obstruction certified")
    return dict(pairing=pairing,positive_definite=_pd(D),verdict=verdict)


def packing_rank_lower(D,edges,r):
    """Sufficient lower certificate for cp-rank > r; not a decision test."""
    D=tuple(tuple(map(Q,row)) for row in D)
    n=len(D)
    if not isinstance(r,int) or r<1 or not n or any(len(row)!=n or min(row)<0 for row in D):
        raise ValueError("need nonnegative square D and positive integer r")
    if any(D[i][j]!=D[j][i] for i,j in combinations(range(n),2)):
        raise ValueError("need symmetric D")
    E={tuple(sorted((i,j))) for i,j in edges}
    if not E or any(not 0<=i<j<n for i,j in E):
        raise ValueError("bad marked edges")
    d=max(D[i][i] for i in range(n))
    a=min(D[i][j] for i,j in E)
    threshold=a*a/(r*r*d) if d else Q(0)
    low=max((min(D[i][j] for i,j in combinations(sorted(set(e+f)),2))
             for e,f in combinations(E,2)),default=Q(0))
    return dict(certified=len(E)>r and low<threshold,low=low,threshold=threshold)


def example(inside=True):
    # Factors of (2I+A(C5))^2, or I+J to start strictly positive.
    V=[[Q((2 if i==j else 1) if inside else (2 if i==j else int((i-j)%5 in (1,4))))
         for i in range(5)] for j in range(5)]
    return [V for a in range(5)]


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("compile","obstruct","example"))
    p.add_argument("paths",nargs="*")
    p.add_argument("--strictify",action="store_true")
    a=p.parse_args()
    try:
        if a.mode=="example" and not a.paths:
            out=compile_model(example())
        elif a.mode=="compile" and len(a.paths)==1:
            with open(a.paths[0],encoding="utf-8") as f:
                out=compile_model(json.load(f,parse_float=str),a.strictify)
        elif a.mode=="obstruct" and len(a.paths)==2:
            with open(a.paths[0],encoding="utf-8") as f,open(a.paths[1],encoding="utf-8") as g:
                out=triangle_free_obstruction(json.load(f,parse_float=str),json.load(g))
        else:
            p.error("use example, compile factors.json, or obstruct slice.json edges.json")
        print(json.dumps(out,default=str))
    except (ValueError,ZeroDivisionError,OSError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
