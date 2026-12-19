"""Exact row sign stabilization by kernel projection (stdlib Python 3).

Public filename row_stable_direction.py. For each row a_i with reading error
bounded by bounds_i, output a direction e: either a_i*e=0, or a_i*e has
the same strict sign as a_i*d+error for every allowed error. The projection
distance and the chosen wiped rows are exact. No distance optimality is
claimed for this search. CLI stdin JSON or --demo; integers/rational strings.
"""
import argparse
from fractions import Fraction as Q
import json
import sys


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def _basis(A,indices):
    echelon={}
    taken=[]
    for i in indices:
        v=list(A[i])
        for k,b in sorted(echelon.items()):
            f=v[k]
            if f:
                v=[x-f*y for x,y in zip(v,b)]
        k=next((k for k,x in enumerate(v) if x),None)
        if k is None: continue
        f=v[k]
        echelon[k]=[x/f for x in v]
        taken.append(i)
    return taken


def _solve(H,b):
    a=[list(row)+[z] for row,z in zip(H,b)]
    n=len(a)
    for i in range(n):
        # Gram matrix of independent rows is positive definite.
        q=a[i][i]
        a[i]=[x/q for x in a[i]]
        for j in range(n):
            if j!=i:
                v=a[j][i]
                a[j]=[x-v*y for x,y in zip(a[j],a[i])]
    return tuple(row[-1] for row in a)


def stable_direction(matrix,direction,bounds):
    """Project away enough noisy rows. Bounds may be scalar or row vector."""
    d=tuple(map(Q,direction))
    if not d:
        raise ValueError('nonempty direction is required')
    A=tuple(tuple(map(Q,row)) for row in matrix)
    m=len(A)
    if any(len(row)!=len(d) for row in A):
        raise ValueError('inconsistent matrix width')
    eps=tuple(map(Q,bounds)) if isinstance(bounds,(list,tuple)) else (Q(bounds),)*m
    if len(eps)!=m or any(x<0 for x in eps):
        raise ValueError('invalid error bounds')
    q=tuple(dot(a,d) for a in A)
    chosen={i for i,z in enumerate(q) if abs(z)<=eps[i]}
    rounds=[tuple(sorted(chosen))]
    for count in range(m+1):
        basis=_basis(A,sorted(chosen))
        B=[A[i] for i in basis]
        alpha=_solve([[dot(a,b) for b in B] for a in B],[q[i] for i in basis])
        e=tuple(d0-dot(col,alpha) for d0,col in zip(d,zip(*B))) if B else d
        v=tuple(dot(a,e) for a in A)
        bad={i for i,z in enumerate(v) if i not in chosen and z*q[i]<=0}
        if not bad:
            zeros=tuple(i for i,z in enumerate(v) if not z)
            signs=tuple((z>0)-(z<0) for z in v)
            diff=tuple(x-y for x,y in zip(d,e))
            return {'direction':e,'zero_rows':zeros,'output_signs':signs,'projection_error_sq':dot(diff,diff),
                    'projection_indices':tuple(basis),'projection_coefficients':alpha,
                    'cleanup_rounds':tuple(rounds)}
        chosen |= bad
        rounds.append(tuple(sorted(chosen)))
    raise ArithmeticError('contradiction: cleanup did not terminate')


def _json(x):
    if isinstance(x,Q):
        return int(x) if x.denominator==1 else str(x)
    raise TypeError('expected Fraction')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--demo',action='store_true')
    a=p.parse_args()
    data=({'matrix':[[1,0],[3,1],[0,1]],'direction':['1/10','-1/5'],'bounds':'1/10'}
          if a.demo else json.load(sys.stdin))
    print(json.dumps(stable_direction(**data),default=_json,sort_keys=True))


if __name__=='__main__':
    main()
