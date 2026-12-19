"""Exact small-dimensional compiler: a pointed H-polyhedron's bounded faces
as the actual positive-weight diagonal squared-residual regression image.

Public filename bounded_face_regression.py, stdlib Python 3.
JSON: {"matrix":[[1,0],[0,1],[1,1]],"rhs":[0,0,1]}
means D={x: matrix*x >= rhs}. Run --demo for two triangles + bridge.
Option --face INDEX prints a positive regression witness at its centroid.
No caller-supplied data are sent anywhere. Basis enumeration is exponential.
"""
import argparse
from fractions import Fraction as Q
from itertools import combinations
import json
import sys


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def rref(rows,n):
    a=[list(map(Q,row)) for row in rows]
    piv=[]
    for i in range(n):
        r=len(piv)
        j=next((j for j in range(r,len(a)) if a[j][i]),None)
        if j is None: continue
        a[r],a[j]=a[j],a[r]
        p=a[r][i]
        a[r]=[x/p for x in a[r]]
        for j in range(len(a)):
            if j!=r and a[j][i]:
                p=a[j][i]
                a[j]=[x-p*y for x,y in zip(a[j],a[r])]
        piv.append(i)
    return a,piv


def solve_unique(A,b,k):
    a,p=rref([list(row)+[z] for row,z in zip(A,b)],k)
    if len(p)!=k or any(row[-1] for row in a[len(p):]):
        return None
    return tuple(a[i][-1] for i in range(k))


def compile_polyhedron(matrix,rhs):
    B=tuple(tuple(map(Q,row)) for row in matrix)
    h=tuple(map(Q,rhs))
    if not B or not B[0] or len(B)!=len(h) or any(len(row)!=len(B[0]) for row in B):
        raise ValueError('nonempty rectangular matrix and matching rhs required')
    m=len(B)
    d=len(B[0])
    if len(rref(B,d)[1])!=d:
        raise ValueError('polyhedron has lineality or is given with rank-deficient normals')
    vertices=set()
    for I in combinations(range(m),d):
        x=solve_unique([B[i] for i in I],[h[i] for i in I],d)
        if x is not None and all(dot(row,x)>=z for row,z in zip(B,h)):
            vertices.add(x)
    if not vertices:
        raise ValueError('pointed H-polyhedron is empty')
    rays=set()
    for I in combinations(range(m),d-1):
        z,p=rref([B[i] for i in I],d)
        if len(p)!=d-1: continue
        j=next(i for i in range(d) if i not in p)
        v=[Q(0)]*d
        v[j]=1
        for i,k in enumerate(p):
            v[k]=-z[i][j]
        for s in [-1,1]:
            e=tuple(s*x/sum(map(abs,v)) for x in v)
            if all(dot(row,e)>=0 for row in B):
                rays.add(e)
    V,R=tuple(sorted(vertices)),tuple(sorted(rays))
    zeroV=[frozenset(i for i,x in enumerate(V) if dot(row,x)==z) for row,z in zip(B,h)]
    zeroR=[frozenset(i for i,x in enumerate(R) if dot(row,x)==0) for row in B]
    states={(frozenset(range(len(V))),frozenset(range(len(R))))}
    for v,r in zip(zeroV,zeroR):
        states |= {(p&v,q&r) for p,q in states if p&v}
    face_sets=sorted({tuple(sorted(v)) for v,r in states if not r},key=lambda x:(len(x),x))
    bounded=[]
    for face in face_sets:
        active=tuple(j for j in range(m) if set(face)<=zeroV[j])
        base=V[face[0]]
        rank=len(rref([[a-b for a,b in zip(V[i],base)] for i in face[1:]],d)[1])
        bounded.append({'vertices':face,'active':active,'dimension':rank})
    return {'matrix':B,'rhs':h,'regression_response':tuple(z-1 for z in h),
            'vertices':V,'rays':R,'bounded_faces':bounded}


def positive_exposing_coefficients(data,face_index):
    """Return c>0 such that B^T c exposes exactly that bounded face."""
    B,R=data['matrix'],data['rays']
    d,m=len(B[0]),len(B)
    F=data['bounded_faces'][face_index]
    colsum=tuple(map(sum,zip(*B)))
    N=tuple(sum(B[i][j] for i in F['active']) for j in range(d))
    eps=min((dot(N,r)/dot(colsum,r)/2 for r in R),default=Q(1))
    if eps<=0: raise ArithmeticError('attempted to expose an unbounded face')
    b=tuple(y-eps*z for y,z in zip(N,colsum))
    for k in range(min(d,m)+1):
        for J in combinations(range(m),k):
            a=solve_unique([[B[i][j] for i in J] for j in range(d)],b,k)
            if a is None or any(x<0 for x in a): continue
            c=[eps]*m
            for i,v in zip(J,a): c[i]+=v
            return tuple(c)
    raise ArithmeticError('failed conic certificate')


def fit_certificate(data,face_index,barycentric=None):
    """Positive weights attaining a prescribed convex combination in a face."""
    F=data['bounded_faces'][face_index]['vertices']
    q=[Q(1,len(F))]*len(F) if barycentric is None else list(map(Q,barycentric))
    if len(q)!=len(F) or sum(q)!=1 or any(x<0 for x in q):
        raise ValueError('barycentric coordinates must be nonnegative and in face order')
    points=[data['vertices'][i] for i in F]
    x=tuple(dot(q,col) for col in zip(*points))
    r=tuple(dot(row,x)-b for row,b in zip(data['matrix'],data['regression_response']))
    c=positive_exposing_coefficients(data,face_index)
    w=tuple(a/b for a,b in zip(c,r))
    return {'point':x,'weights':w,'linear_coefficients':c}


def demo():
    slopes=((0,0),(3,0),(3,3),(0,3),(2,1),(1,2))
    h=(0,-3,0,-3,Q(-1,2),Q(-1,2))
    return compile_polyhedron([(*u,-1) for u in slopes],h)


def _json(x):
    if isinstance(x,Q):
        return int(x) if x.denominator==1 else str(x)
    raise TypeError('expected an exact Fraction')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--demo',action='store_true')
    p.add_argument('--face',type=int)
    a=p.parse_args()
    if a.demo:
        out=demo()
    else:
        j=json.load(sys.stdin)
        out=compile_polyhedron(j['matrix'],j['rhs'])
    if a.face is not None:
        out['fit_certificate']=fit_certificate(out,a.face)
    print(json.dumps(out,default=_json,sort_keys=True))


if __name__=='__main__':
    main()
