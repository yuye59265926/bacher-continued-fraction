"""Exact rational trust-region solution enclosure, strictly SPD, stdlib.

Public filename metric_trust_bracket.py. Minimize .5*x^T H*x-c^T x
subject to x^T G*x <= radius_sq. Supply symmetric positive definite H,G;
G defaults to identity. stdin JSON example:
    {"H":[[2,1],[1,2]],"c":[5,1],"radius_sq":"1/2","metric_tol_sq":"1/1000000"}
or run --demo. All outputs are exact rational strings or integers.
The feasible point's solution error in G-norm squared and its objective
suboptimality have certified upper bounds. This is not a general QP solver.
"""
from fractions import Fraction as Q
import argparse
import json
import sys


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def multiply(a,x):
    return tuple(dot(row,x) for row in a)


def norm_sq(G,x):
    return dot(x,multiply(G,x))


def _matrix(a,n):
    a=tuple(tuple(map(Q,row)) for row in a)
    if len(a)!=n or any(len(row)!=n for row in a):
        raise ValueError('matrix has incorrect shape')
    if any(a[i][j]!=a[j][i] for i in range(n) for j in range(i)):
        raise ValueError('matrix is not symmetric')
    return a


def _ldl(a):
    n=len(a)
    L=[[Q(i==j) for j in range(n)] for i in range(n)]
    d=[]
    for j in range(n):
        piv=a[j][j]-sum(L[j][k]**2*d[k] for k in range(j))
        if piv<=0:
            raise ValueError('matrix is not positive definite')
        d.append(piv)
        for i in range(j+1,n):
            L[i][j]=(a[i][j]-sum(L[i][k]*L[j][k]*d[k] for k in range(j)))/piv
    return L,d


def _solve(a,b):
    L,d=_ldl(a)
    n=len(d)
    y=[Q(0)]*n
    x=[Q(0)]*n
    for i in range(n):
        y[i]=b[i]-sum(L[i][j]*y[j] for j in range(i))
    for i in reversed(range(n)):
        x[i]=y[i]/d[i]-sum(L[j][i]*x[j] for j in range(i+1,n))
    return tuple(x)


def bracket(H,c,radius_sq,G=None,metric_tol_sq=Q(1,10**12),budget=2048):
    """Return a feasible solution, brackets, and rigorous metric/gap bounds."""
    c=tuple(map(Q,c))
    n=len(c)
    H=_matrix(H,n)
    G=_matrix(G if G is not None else [[int(i==j) for j in range(n)] for i in range(n)],n)
    s,tol=Q(radius_sq),Q(metric_tol_sq)
    if s<0 or tol<=0 or type(budget) is not int or budget<=0:
        raise ValueError('radius or tolerance/budget invalid')
    _ldl(H)
    _ldl(G)
    if s==0:
        return {'point':(Q(0),)*n,'metric_error_sq':0,'objective_gap':0,'status':'singleton'}
    x0=_solve(H,c)
    if norm_sq(G,x0)<=s:
        return {'point':x0,'metric_error_sq':0,'objective_gap':0,'lambda_bracket':(0,0),'status':'unconstrained'}
    def sol(la):
        return _solve([tuple(u+la*v for u,v in zip(r,g)) for r,g in zip(H,G)],c)
    lo,hi=Q(0),Q(1)
    xl,xh=x0,sol(hi)
    nsteps=1
    while norm_sq(G,xh)>s:
        if nsteps>=budget:
            raise RuntimeError('budget exhausted before bracketing')
        lo,xl=hi,xh
        hi*=2
        xh=sol(hi)
        nsteps+=1
    while True:
        qh=norm_sq(G,xh)
        if qh==s:
            lo,xl=hi,xh
        error=norm_sq(G,tuple(a-b for a,b in zip(xl,xh)))
        if error<=tol:
            return {'status':'active','point':xh,'lower_multiplier_point':xl,
                    'lambda_bracket':(lo,hi),'metric_error_sq':error,
                    'objective_gap':hi*(s-qh)/2,'solves':nsteps}
        if nsteps>=budget:
            raise RuntimeError('budget exhausted before certifying tolerance')
        mid=(lo+hi)/2
        xm=sol(mid)
        if norm_sq(G,xm)<=s:
            hi,xh=mid,xm
        else:
            lo,xl=mid,xm
        nsteps+=1


def _json(x):
    if isinstance(x,Q):
        return int(x) if x.denominator==1 else str(x)
    raise TypeError('expected Fraction')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--demo',action='store_true')
    a=p.parse_args()
    args={'H':[[2,1],[1,2]],'c':[5,1],'radius_sq':'1/2'} if a.demo else json.load(sys.stdin)
    print(json.dumps(bracket(**args),default=_json,sort_keys=True))


if __name__=='__main__':
    main()
