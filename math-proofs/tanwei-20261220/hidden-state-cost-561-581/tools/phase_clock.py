"""Exact state-size certificates for a damped disk clock.

The angle is specified by an exact rational unit complex pair (cos,sin).
sector_excludes() gives a sufficient lower bound using stochastic powers.
regular_upper() gives a sufficient even polygon size using rational tests.
compile_small() proposes rational near-regular vertices and checks them
exactly, then emits a strictly positive deterministic-emission HMM.
Only the optional compiler imports A91 refresh_disk; Python stdlib otherwise.
"""
from fractions import Fraction as F
from math import lcm, pi, tan
import json
import sys


def _f(x):
    if isinstance(x,float):raise TypeError("use exact rational input")
    return F(x)


def _data(c,s,eta):
    c,s,eta=map(_f,(c,s,eta))
    if c*c+s*s!=1 or not s or not 0<eta<1:
        raise ValueError("need a nonreal unit phase and 0<eta<1")
    return c,s,eta


def sector_excludes(n,c,s,eta,max_power=None):
    """None means no witness found, not possible realization.
    A witness excludes all HMMs with <=n states for the cooled clock.
    """
    c,s,eta=_data(c,s,eta)
    if not isinstance(n,int) or n<1:raise ValueError("invalid n")
    if n<=2:return dict(kind="nonreal")
    Q=4*n if max_power is None else max_power
    if not isinstance(Q,int) or Q<1:raise ValueError("invalid power cap")
    a,b=(1-eta)*c,(1-eta)*s
    d=lcm(a.denominator,b.denominator);A,B=int(a*d),int(b*d)
    x,y,z=1,0,1
    for q in range(1,Q+1):
        x,y,z=A*x-B*y,B*x+A*y,z*d
        h=3*abs(y)-n*(z-x)
        if h>0:return dict(kind="sector",power=q,re=F(x,z),im=F(y,z),margin=F(h,n*z))
    return None


def regular_upper(c,s,eta,cap=4096,positive=True):
    """Exact sufficient even regular polygon and deterministic state counts.
    If positive=True, reserve half the refresh to force positive transitions.
    """
    c,s,eta=_data(c,s,eta)
    if not isinstance(cap,int) or cap<4:raise ValueError("invalid dimension cap")
    a=eta/2 if positive else eta
    d=lcm(c.denominator,s.denominator);C,S=int(c*d),int(s*d)
    x,y,z=1,0,1
    for m in range(1,cap+1):
        x,y,z=C*x-S*y,S*x+C*y,z*d
        if m<4 or m%2:continue
        if F(5,m*m)<=a:
            return dict(vertices=m,states=m+2,cool=a,method="universal")
        if 169*((z-x)**2+y*y)*a.denominator**2<=a.numerator**2*m**4*z*z:
            return dict(vertices=m,states=m+2,cool=a,method="phase return")
    return None


def _rational_vertices(m,bits):
    # Floats are proposals only. Every membership below is checked exactly.
    D=1<<bits
    V=[]
    for j in range(m//2):
        z=F(round(tan(pi*j/m)*D),D)
        V.append(((1-z*z)/(1+z*z),2*z/(1+z*z)))
    return V+[(-x,-y) for x,y in V]


def compile_small(c,s,eta,m,bits=(16,24,32,40,48)):
    """Compile a rational (possibly near-regular) certificate with m+2 states.
    Failure of these proposals is not a mathematical obstruction.
    """
    from refresh_disk import barycentric,stationary_projection
    c,s,eta=_data(c,s,eta)
    if not isinstance(m,int) or m<4 or m%2:raise ValueError("need even m>=4")
    a=eta/2;r=1-a
    for b in bits:
        V=_rational_vertices(m,b)
        if len(set(V))!=m:continue
        W=V+[(r,F(0)),(-r,F(0))]
        P=[]
        try:
            for x,y in W:
                v=(r*(c*x-s*y),r*(s*x+c*y))
                dec=barycentric([(F(0),F(0))]+V,v)
                row=[F(0)]*(m+2)
                for j,w in dec.items():
                    if j:row[j-1]+=w/2
                    else:
                        row[0]+=w/4
                        row[m//2]+=w/4
                row[m]=(1+x)/4;row[m+1]=(1-x)/4
                P.append(row)
        except (ValueError,ZeroDivisionError):
            continue
        initial=[F(0)]*(m+2);initial[0]=initial[m//2]=F(1,2)
        p=stationary_projection(P,initial)
        assert sum(z*x for z,(x,y) in zip(p,W))==sum(z*y for z,(x,y) in zip(p,W))==0
        I=[i for i,z in enumerate(p) if z]
        h=(eta-a)/(1-a)
        T=[[(1-h)*P[i][j]+h*p[j] for j in I] for i in I]
        assert all(sum(row)==1 for row in T)
        return dict(P=T,pi=[p[i] for i in I],labels=[0 if i<m else i-m+1 for i in I],
                    vertices=V,certified_refresh=h,proposal_bits=b)
    raise ValueError("no rational proposal passed exact polygon checks")


def _cli():
    x=json.load(sys.stdin);a=(x["cos"],x["sin"],x["eta"])
    out={"upper":regular_upper(*a,x.get("cap",4096))}
    if "exclude_n" in x:out["lower_witness"]=sector_excludes(x["exclude_n"],*a)
    if x.get("compile") and out["upper"]:
        out["model"]=compile_small(*a,out["upper"]["vertices"])
    print(json.dumps(out,default=str))


if __name__=="__main__":
    _cli()
