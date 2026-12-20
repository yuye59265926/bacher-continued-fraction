"""Exact bipartite hidden-state separation family (#566).

For even k>=2, m=2k labels, fixed rational gamma, lambda in (0,1),
constructs the same positive order-two law at optimum refresh in m^2
unrestricted states and m*k^2 ordinary reversible states. The exact
minimum-size gap persists on a certified interval below that optimum.

Core statistics/terms/ratio use only Python stdlib. Optional models()
requires A83 pair_refresh_socp.py and A87 reflection_refresh.py.
JSON stdin: {"k":4,"gamma":"1/3","lambda":"1/2","models":false}.
"""
from fractions import Fraction as F
import json
import sys


def _f(x):
    if isinstance(x,float):raise TypeError("use rational input")
    return F(x)


def family(k,gamma,lam):
    if not isinstance(k,int) or k<2 or k%2:
        raise ValueError("rational factor recipe requires positive even k>=2")
    g,l=_f(gamma),_f(lam)
    if not 0<g<1 or not 0<l<1:raise ValueError("gamma and lambda must be in (0,1)")
    m=2*k;mu=F(1,m);ell=mu*(1-g);d=mu*g;s=d*d;v=l*l
    sig=[[((k-1+k*v)*s if i==j else
           -s if (i<k)==(j<k) else -v*s) for j in range(m)]
         for i in range(m)]
    D=[[[mu*(mu*mu+sig[i][j]) for j in range(m)]
         for _ in range(m)] for i in range(m)]
    terms=[]
    for i in range(k):
        for j in range(k):
            a=l if (i+j)%2==0 else -l
            w=[F(0)]*m;w[i]=1+a;w[j+k]=1-a
            terms.append((s,w))
    t=(1-g)**2
    R=k*k-1
    rho=(1-v)**2/(6*((1+v)*k+1)*R*R)
    gap=g*rho*rho/(1+rho)
    return dict(k=k,m=m,mu=mu,ell=ell,d=d,s=s,kappa=v,lambda_=l,
                t=t,delta=min(t,gap),ratio_cap=d*rho,rho=rho,
                least_unrestricted=m*m,least_reversible=m*k*k,
                D=D,Sigma=sig,terms=terms)


def signed_ratio(k,gamma,lam,t,n):
    """Numerator/linear-coefficient ratio in the length-n probe;
    probe has zero shifted moment at every second-neighbor step."""
    C=family(k,gamma,lam);t=_f(t)
    if not 0<=t<=C["t"] or not isinstance(n,int) or n<1:
        raise ValueError("probe needs 0<=t<=optimum and integer n>=1")
    d,ell,mu=C["d"],C["ell"],C["mu"]
    A=ell*_f(gamma);s=C["t"]-t
    z=A+mu*s
    for _ in range(n-1):
        z=((A+mu*s)*z+mu*d*s)/(z+A)
    return z


def models(k,gamma,lam):
    from pair_refresh_socp import realize
    from reflection_refresh import compile_reversible
    C=family(k,gamma,lam);m=C["m"];D=C["D"];t=C["t"]
    u=C["d"]*(1-_f(gamma))
    Q=realize(D,t,[[u]*m for _ in range(m)])
    R=compile_reversible(D,t,[[C["ell"]]*m for _ in range(m)],[C["terms"]]*m)
    return C,Q,R


def _cli():
    x=json.load(sys.stdin);a=(x["k"],x["gamma"],x["lambda"])
    keys=("m","t","delta","ratio_cap","least_unrestricted","least_reversible")
    if x.get("models"):
        C,Q,R=models(*a)
        out={"summary":{k:C[k] for k in keys},"unrestricted":Q,"reversible":R}
    else:
        C=family(*a);out={k:C[k] for k in keys}
    print(json.dumps(out,default=str))


if __name__=="__main__":
    _cli()
