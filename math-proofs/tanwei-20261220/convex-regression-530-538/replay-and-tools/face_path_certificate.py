"""Exact polynomial face-path certificate for F+tG, rational data.

Public filename face_path_certificate.py, stdlib only. F has Hessian H
and linear term h, G has Hessian B and linear term g. Give origin p of the
face affine space and independent directions U as vectors (possibly empty).
lower rows use {"normal":[...],"rhs":...}, strict face facets.
upper points represent actual immediate superfaces. Formula output uses
ascending rational coefficients. Sturm counts distinct positive roots.
The caller is responsible for genuine face data and H>=0,B>0. Not a global
face enumerator or a numerical QP solver. stdin JSON or --demo.
"""
import argparse
from fractions import Fraction as Q
import json
import sys


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def _trim(a):
    a=list(a)
    while len(a)>1 and not a[-1]: a.pop()
    return tuple(a or [Q(0)])


def _padd(a,b):
    c=[Q(0)]*max(len(a),len(b))
    for i,x in enumerate(a): c[i]+=x
    for i,x in enumerate(b): c[i]+=x
    return _trim(c)


def _scale(a,s):
    return _trim([s*x for x in a])


def _mul(a,b):
    c=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return _trim(c)


def _combine(polys,coefs):
    c=(Q(0),)
    for p,a in zip(polys,coefs): c=_padd(c,_scale(p,a))
    return c


def _det(A):
    n=len(A)
    if not A: return (Q(1),)
    if n==1: return A[0][0]
    terms=[]
    for j,x in enumerate(A[0]):
        if any(x):
            sub=[r[:j]+r[j+1:] for r in A[1:]]
            terms.append(_scale(_mul(x,_det(sub)),(-1)**j))
    return _combine(terms,[1]*len(terms))


def _rem(a,b):
    a=list(_trim(a))
    b=_trim(b)
    while any(a) and len(a)>=len(b):
        s=a[-1]/b[-1]
        j=len(a)-len(b)
        for k,x in enumerate(b): a[j+k]-=s*x
        a=list(_trim(a))
    return tuple(a)


def positive_roots(poly):
    """Count distinct roots on (0,+inf); zero polynomial gives None."""
    a=_trim(tuple(map(Q,poly)))
    if not any(a): return None
    if len(a)==1: return 0
    b=_trim([i*a[i] for i in range(1,len(a))])
    s=[a,b]
    while True:
        r=_rem(s[-2],s[-1])
        if not any(r): break
        s.append(_scale(r,-1))
    def changes(v):
        return sum(a*b<0 for a,b in zip(v,v[1:]))
    zero_plus=[next(v for v in f if v) for f in s]
    plus_infty=[f[-1] for f in s]
    return changes(zero_plus)-changes(plus_infty)


def _vec(a,n):
    a=tuple(map(Q,a))
    if len(a)!=n: raise ValueError('invalid vector size')
    return a


def face_formula(H,h,B,g,p,U,lower=(),upper=()):
    p=tuple(map(Q,p))
    n=len(p)
    if not n or len(H)!=n or len(B)!=n: raise ValueError('invalid shapes')
    H,B=[_vec(r,n) for r in H],[_vec(r,n) for r in B]
    h,g=_vec(h,n),_vec(g,n)
    U=[_vec(u,n) for u in U]
    k=len(U)
    Hp=tuple(dot(r,p)+z for r,z in zip(H,h))
    Bp=tuple(dot(r,p)+z for r,z in zip(B,g))
    Hu=[tuple(dot(r,u) for r in H) for u in U]
    Bu=[tuple(dot(r,u) for r in B) for u in U]
    A=[[_trim((dot(u,a),dot(u,b))) for a,b in zip(Hu,Bu)] for u in U]
    rhs=[_trim((-dot(u,Hp),-dot(u,Bp))) for u in U]
    den=_det(A)
    if not any(den): raise ValueError('degenerate affine basis')
    znum=[_det([r[:j]+[rhs[i]]+r[j+1:] for i,r in enumerate(A)]) for j in range(k)]
    pos=[_combine([den]+znum,[p[i]]+[u[i] for u in U]) for i in range(n)]
    grad=[_padd(_combine(pos,rowH),_mul((0,1),_combine(pos,rowB)))
          for rowH,rowB in zip(H,B)]
    grad=[_padd(v,_mul(den,(a,b))) for v,a,b in zip(grad,h,g)]
    tests=[]
    for test in lower:
        a,b=_vec(test['normal'],n),Q(test['rhs'])
        num=_padd(_scale(den,b),_scale(_combine(pos,a),-1))
        tests.append({'strict':True,'poly':num,'positive_roots':positive_roots(num)})
    for v in upper:
        v=_vec(v,n)
        num=_combine(grad,[x-y for x,y in zip(v,p)])
        tests.append({'strict':False,'poly':num,'positive_roots':positive_roots(num)})
    impossible=any(t['strict'] and t['positive_roots'] is None for t in tests)
    return {'dimension':k,'denominator':den,'position_numerators':pos,'tests':tests,
            'open_intervals_upper':0 if impossible else
                     1+sum(t['positive_roots'] or 0 for t in tests)}


def _eval(a,t):
    z=Q(0)
    for v in reversed(a):
        z=z*t+v
    return z


def at(formula,t):
    t=Q(t)
    d=_eval(formula['denominator'],t)
    if t<=0 or d<=0:
        raise ValueError('t must be positive with positive denominator')
    values=[_eval(x['poly'],t) for x in formula['tests']]
    return {'point':tuple(_eval(p,t)/d for p in formula['position_numerators']),
            'passes':all(v>0 if a['strict'] else v>=0 for v,a in zip(values,formula['tests'])),
            'test_numerators':values}


def demo():
    return {'H':[[1,0],[0,1]],'h':[0,Q(1,6)],
            'B':[[1,Q(1,2)],[Q(1,2),1]],'g':[-1,Q(-5,12)],
            'p':[0,0],'U':[[1,0]],
            'lower':[{'normal':[1,0],'rhs':2},{'normal':[-1,0],'rhs':2}],
            'upper':[[0,1]]}


def _json(x):
    if isinstance(x,Q): return int(x) if x.denominator==1 else str(x)
    raise TypeError('expected Fraction')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--demo',action='store_true')
    a=p.parse_args()
    d=dict(demo(),evaluate=['1/2','3/2',3]) if a.demo else json.load(sys.stdin)
    q=d.pop('evaluate',[])
    f=face_formula(**d)
    if q: f['evaluations']=[at(f,t) for t in q]
    print(json.dumps(f,default=_json,sort_keys=True))


if __name__=='__main__':
    main()
