"""Compile facial complexes into exact diagonal regression benchmarks.

Stdlib Python 3. Public filename: simplex_regression_compiler.py.
stdin JSON: {"vertices":3,"facets":[[0,1],[1,2],[0,2]],
             "kappa":"11/10", "target":["1/10000","0","0"]}
kappa is optional; target (last-coordinate barycentric amounts) is optional.
Feasible set: x=transform*z for z>=0, sum(z)<=radius. Design A=I.
Fractions are serialized as integers or p/q strings. No external solver.
"""
from fractions import Fraction as Q
import argparse
import json
import sys


def compile_instance(vertices, facets, kappa=None):
    if type(vertices) is not int or vertices < 0:
        raise ValueError('vertices must be nonnegative integer')
    fs = [tuple(sorted(set(F))) for F in facets]
    if any(type(j) is not int or not 0 <= j < vertices for F in fs for j in F):
        raise ValueError('facet index out of range')
    fs = sorted(set(fs) | {()})  # Include one empty auxiliary row.
    m, k = len(fs), vertices
    g = [[m*int(j not in F)-1 for j in range(k)] for F in fs]
    bounded = kappa is not None
    a = int(bounded)
    transform = [[int(i==j) for j in range(m+a+k)] for i in range(m+a+k)]
    for i in range(m):
        transform[i][m+a:] = g[i][:]
    if bounded:
        transform[m][m+a:] = [-1]*k
        K = Q(kappa)
        if K <= 1:
            raise ValueError('box ratio must exceed 1')
        delta = (K-1)/4
        B0 = Q(m*m+2)/K
        rho = min(Q(1),B0/2,delta/(8*(m**3+K+1)))
        S = [sum(row[j] for row in g) for j in range(k)]
        B = [m*m+2-L+delta/4 for L in S]
        response = [-1-rho]*m+[-B0]+[-v for v in B]
    else:
        K, rho = None, Q(1)
        response = [-2]*(m+k)
    return {'facets':fs,'vertices':k,'transform':transform,'response':response,
            'design':'identity','radius':rho,'kappa':K}


def _data(instance):
    m, k = len(instance['facets']), instance['vertices']
    a = int(instance['kappa'] is not None)
    g = [row[m+a:] for row in instance['transform'][:m]]
    return m,k,a,g


def cover_obstruction(instance, support):
    """Return <=m covering columns, or None if a supplied face contains it.

    The returned nonempty set S has nonnegative sum of primary columns, yet
    any fit with this support would require those column products negative.
    This obstruction is for the instance's original weight mode.
    """
    m,k,a,g = _data(instance)
    J = set(support)
    if any(type(j) is not int or not 0<=j<k for j in J):
        raise ValueError('invalid support')
    if any(J <= set(F) for F in instance['facets']):
        return None
    return tuple(sorted({min(J-set(F)) for F in instance['facets']}))


def target_certificate(instance, target, relax_box=False):
    """Exact certificate for specified t, with y=0 (and anchor z=0).

    Returns 'point', 'weights' and barycentric 'coordinates' for a unique
    fit, or 'cover_columns' for nonattainability. With relax_box=True on a
    box instance, returns the full-positive-weight witness instead.
    """
    m,k,a,g = _data(instance)
    t = tuple(map(Q,target))
    s = sum(t)
    if len(t)!=k or any(v<0 for v in t) or s>instance['radius']:
        raise ValueError('target outside simplex face')
    J = {j for j,z in enumerate(t) if z>0}
    f = next((i for i,F in enumerate(instance['facets']) if J <= set(F)),None)
    if f is None and not (a and relax_box):
        return {'attainable':False,'cover_columns':cover_obstruction(instance,J)}
    x = tuple(sum(z*v for z,v in zip(grow,t)) for grow in g) + ((-s,) if a else ()) + t
    residual = tuple(v-b for v,b in zip(x,instance['response']))
    if not a:
        c = [Q(m*m if i==f else 1) for i in range(m)]
    elif relax_box:
        c = [Q(1)]*m
    else:
        K = instance['kappa']
        delta = (K-1)/4
        c = [1+(delta if i==f else m*instance['radius']) for i in range(m)]
    col = [sum(g[i][j]*c[i] for i in range(m)) for j in range(k)]
    if not a:
        v = [-L if j in J else 1+max(0,-L) for j,L in enumerate(col)]
        coef = c+v
    elif relax_box:
        c0 = 1+max([Q(0)]+col)
        v = [c0-L+int(j not in J) for j,L in enumerate(col)]
        coef = c+[c0]+v
    else:
        c0 = K*residual[m]
        v = [c0-L if j in J else K*residual[m+1+j] for j,L in enumerate(col)]
        coef = c+[c0]+v
    w = tuple(d/r for d,r in zip(coef,residual))
    return {'attainable':True,'point':x,'coordinates':(Q(0),)*(m+a)+t,'weights':w}


def _json(f):
    if isinstance(f,Q):
        return int(f) if f.denominator==1 else str(f)
    raise TypeError('expected exact Fraction')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--demo',action='store_true')
    args=p.parse_args()
    data={'vertices':3,'facets':[[0,1],[1,2],[0,2]],'kappa':'11/10'} if args.demo else json.load(sys.stdin)
    ins=compile_instance(data['vertices'],data['facets'],data.get('kappa'))
    if 'target' in data:
        ins['certificate']=target_certificate(ins,data['target'],data.get('relax_box',False))
    print(json.dumps(ins,default=_json,sort_keys=True))


if __name__=='__main__':
    main()
