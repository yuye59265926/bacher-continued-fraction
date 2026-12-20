"""Exact finite Jacobi-walk screens and a certified limiting bracket.

Generic input: beta[v]>=0, edges=(source,target,sigma) with 0<sigma<=beta[target].
A walk's tridiagonal matrix has diagonal beta[v0]-t initially, beta[v]-sigma-t
after each edge, and neighboring off-diagonal -sqrt(t*sigma).
Python standard library only, except optional from_triples() needs A83.
JSON stdin: {"beta":[...],"edges":[[i,j,sigma],...],"t":"...","L":...}
If t is omitted, return a certified limiting bracket via window bisection.
"""
from fractions import Fraction as F
from math import isqrt
import json
import sys


def _f(x):
    if isinstance(x,float):
        raise TypeError("supply exact rationals, not floats")
    return F(x)


def _prepare(beta,edges):
    beta=tuple(map(_f,beta))
    n=len(beta)
    if not n or min(beta)<0: raise ValueError("need nonnegative baselines")
    A=[]
    for i,j,s in edges:
        s=_f(s)
        if not isinstance(i,int) or not isinstance(j,int) or not (
            0<=i<n and 0<=j<n and 0<s<=beta[j]
        ): raise ValueError("bad edge")
        A.append((i,j,s))
    return beta,tuple(A)


def _test(B,E,t,L):
    n=len(B);y=[v-t for v in B]
    parents=[]
    def witness(k,v,last=None):
        path=[v];ids=[]
        for row in reversed(parents[:k]):
            eid=row[v]
            ids.append(eid)
            v=E[eid][0]
            path.append(v)
        path.reverse();ids.reverse()
        if last is not None:
            ids.append(last)
            path.append(E[last][1])
        return dict(passed=False,vertices=path,edge_ids=ids,
                    obstruction="zero prefix extended" if last is not None
                                else "negative final pivot")
    for k in range(L):
        for j,v in enumerate(y):
            if v is not None and v<0:
                return witness(k,j)
        if k+1==L: break
        nxt=[None]*n;pred=[None]*n
        for eid,(i,j,s) in enumerate(E):
            if y[i] is None: continue
            if t and y[i]==0: return witness(k,i,eid)
            x=B[j]-s-t-(t*s/y[i] if t else 0)
            if nxt[j] is None or x<nxt[j]: nxt[j],pred[j]=x,eid
        if all(v is None for v in nxt): break
        y=nxt;parents.append(pred)
    return dict(passed=True,vertices=None,edge_ids=None,obstruction=None)


def window(beta,edges,t,L):
    """Exact PSD test for every walk of at most L vertices, with counter-walk."""
    B,E=_prepare(beta,edges);t=_f(t)
    if not 0<=t<=1 or not isinstance(L,int) or L<1:
        raise ValueError("require 0<=t<=1 and integer L>=1")
    return _test(B,E,t,L)


def _sqrt_upper(x,bits):
    D=1<<bits
    z=isqrt(x.numerator*D*D//x.denominator)
    return F(z,D) if F(z*z,D*D)==x else F(z+1,D)


def margin_bound(t,sigma,L,bits=36):
    """Rational upper bound on localization error, using pi**2<10."""
    t,sigma=_f(t),_f(sigma)
    if not (0<=t<=1 and sigma>=0 and isinstance(L,int) and L>=1
            and isinstance(bits,int) and bits>=0):
        raise ValueError("bad error-bound data")
    return 10*_sqrt_upper(t*sigma,bits)/(L+1)**2+20*sigma/(L+1)**3


def _dag_length(n,E):
    out=[[] for _ in range(n)];incoming=[0]*n
    for i,j,_ in E:
        out[i].append(j);incoming[j]+=1
    todo=[i for i in range(n) if incoming[i]==0]
    length=[1]*n;seen=0
    while todo:
        i=todo.pop();seen+=1
        for j in out[i]:
            length[j]=max(length[j],length[i]+1)
            incoming[j]-=1
            if incoming[j]==0: todo.append(j)
    return max(length) if seen==n else None


def bracket(beta,edges,L,steps=24):
    """Return exact rational bracket for all-walk threshold in [0,1]."""
    B,E=_prepare(beta,edges)
    if not isinstance(L,int) or L<1 or not isinstance(steps,int) or steps<0:
        raise ValueError("bad steps or window")
    if not E:
        a=min(F(1),min(B))
        return dict(lower=a,upper=a,window_lower=a,error=F(0))
    lo,hi=F(0),F(1)
    if _test(B,E,hi,L)["passed"]: lo=hi
    else:
        for _ in range(steps):
            t=(lo+hi)/2
            if _test(B,E,t,L)["passed"]: lo=t
            else: hi=t
    dag=_dag_length(len(B),E)
    error=(F(0) if dag is not None and L>=dag else
           margin_bound(lo,max(s for _,_,s in E),L))
    return dict(lower=max(F(0),lo-error),upper=hi,window_lower=lo,error=error)


def from_triples(D):
    """Compile #560 stationary chronological D to the Jacobi graph.
    Requires A83 pair_refresh_socp.py only for this adapter."""
    from pair_refresh_socp import cone_data
    C=cone_data(D)
    p,mu,d=C["p"],C["mu"],C["d"];m=len(p)
    labels=tuple((a,b) for a in range(m) for b in range(m))
    B=tuple(mu[a][b]/p[b] for a,b in labels)
    E=tuple((j*m+a,a*m+b,-d[j][a][b]/p[b])
            for j in range(m) for a in range(m) for b in range(m) if d[j][a][b]<0)
    return B,E,labels


def _cli():
    x=json.load(sys.stdin)
    B,E,L=x["beta"],x["edges"],x["L"]
    out=window(B,E,x["t"],L) if "t" in x else bracket(B,E,L,x.get("steps",24))
    print(json.dumps(out,default=str))


if __name__=="__main__":
    _cli()
