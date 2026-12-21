"""A331: exact value-only reconstruction of 1D convex piecewise-affine functions.
Use rational arguments and oracle values (int/Fraction). No noise handling.
See #808 for the no-piece-count-advice model and exact query guarantee.
"""
from dataclasses import dataclass
from fractions import Fraction as F


def Q(x):
    if not isinstance(x,(int,F)):
        raise TypeError("use int/Fraction, not float")
    return F(x)


def value(line,x):
    m,b=line
    return m*x+b


def crossing(left,right):
    m,b=left
    v,w=right
    if m>=v:
        raise ValueError("need strictly increasing slopes")
    return (b-w)/(v-m)


def envelope(lines,x):
    x=Q(x)
    return max(value(L,x) for L in lines)


@dataclass(frozen=True)
class Recovery:
    lines:tuple
    knots:tuple
    queries:tuple
    samples:tuple
    proofs:tuple


def recover(oracle, *, slope_bounds=None, endpoint_lines=None, endpoint_values=None,
            max_calls=None):
    """Supply either global (low,high) slope bounds or the two true end pieces.

    With bounds, endpoint_values can be supplied free or are queried.
    With true endpoint lines, the endpoint values are inferred without calls.
    Returns only positive-length pieces, with exact knot coordinates and trace.
    """
    if (slope_bounds is None)==(endpoint_lines is None):
        raise ValueError("supply exactly one type of boundary information")
    S={}
    events=[]
    proofs=[]
    def read(x,kind):
        x=Q(x)
        if not 0<=x<=1:
            raise ValueError("probe outside domain")
        if x not in S:
            if max_calls is not None and len(events)>=max_calls:
                raise RuntimeError("call cap; no certificate")
            S[x]=Q(oracle(x))
            events.append((kind,x,S[x]))
        return S[x]
    if endpoint_lines is not None:
        L,R=[tuple(map(Q,z)) for z in endpoint_lines]
        if endpoint_values is not None:
            raise ValueError("true endpoint lines already give endpoint values")
        S[0],S[1]=value(L,0),value(R,1)
    else:
        a,b=map(Q,slope_bounds)
        if not a<=b:
            raise ValueError("inverted slope bounds")
        if endpoint_values is None:
            read(F(0),"endpoint");read(F(1),"endpoint")
        else:
            S[0],S[1]=map(Q,endpoint_values)
        if not a<=S[1]-S[0]<=b:
            raise ValueError("invalid endpoint data or slope bounds")
        L,R=(a,S[0]),(b,S[1]-b)
    if L==R:
        return Recovery((L,),(),tuple(events),tuple(sorted(S.items())),())
    M=R[0]-L[0]
    if M<=0:
        raise ValueError("inconsistent endpoint lines")
    chain=[L]
    anchor=F(0)
    while True:
        L=chain[-1]
        pivot=crossing(L,R)
        if not anchor<=pivot<=1:
            raise ValueError("inconsistent supporting lines")
        eligible=sorted(x for x,y in S.items()
                        if anchor<x<1 and y>max(value(L,x),value(R,x)))
        if len(eligible)<2:
            z=read(pivot,"end-pivot")
            v=value(L,pivot)
            if z<v:
                raise ValueError("oracle value below certified support")
            if z==v:
                proofs.append(("finish",pivot,z))
                chain.append(R)
                break
            eligible=sorted(x for x,y in S.items()
                            if anchor<x<1 and y>max(value(L,x),value(R,x)))
            if len(eligible)<2:
                radius=min((z-v)/(2*M),(1-pivot)/2,(pivot-anchor)/2)
                if radius<=0:
                    raise ValueError("strict gap at a certified endpoint")
                while pivot+radius in S:
                    radius/=2
                x=pivot+radius
                y=read(x,"gap")
                if y<=max(value(L,x),value(R,x)):
                    raise ValueError("invalid Lipschitz or convexity promise")
                eligible=sorted(set(eligible+[x]))
        if len(eligible)<2:
            raise ValueError("insufficient strict samples")
        u,v=eligible[:2]
        m=(S[v]-S[u])/(v-u)
        h=(m,S[u]-m*u)
        if not L[0]<m<R[0]:
            raise ValueError("secant violates convex upper/lower slopes")
        c=crossing(L,h)
        if not anchor<=c<u or value(R,c)>=value(L,c):
            raise ValueError("inconsistent secant crossing")
        y=read(c,"left-test")
        if y<value(L,c):
            raise ValueError("oracle value below certified support")
        if y==value(L,c):
            proofs.append(("line",c,u,v,h))
            chain.append(h)
            anchor=u
    cuts=[F(0)]+[crossing(a,b) for a,b in zip(chain,chain[1:])]+[F(1)]
    if any(a>b for a,b in zip(cuts,cuts[1:])):
        raise ValueError("inconsistent envelope order")
    active=[(line,a,b) for line,a,b in zip(chain,cuts,cuts[1:]) if a<b]
    lines=tuple(z[0] for z in active)
    knots=tuple(z[2] for z in active[:-1])
    if any(envelope(lines,x)!=y for x,y in S.items()):
        raise ValueError("reconstruction does not fit recorded values")
    return Recovery(lines,knots,tuple(events),tuple(sorted(S.items())),tuple(proofs))


def fixed_panel_collision(xs):
    """Two distinct 3-piece functions with common true endpoint lines and
    identical values at the given nonadaptive locations. Slope bound [0,1].
    """
    xs=tuple(map(Q,xs))
    if any(x<0 or x>1 for x in xs):
        raise ValueError("query outside domain")
    c=F(1,2)
    margin=min((abs(x-c) for x in xs if x!=c),default=F(1,2))
    delta=min(F(1,2),margin)/8
    L,R=(F(0),F(0)),(F(1),-c)
    return tuple((L,(m,delta-m*c),R) for m in (F(1,4),F(3,4)))


def unknown_bound_collision(xs):
    """Identical on a finite given panel, including 0 and 1. No common
    supplied slope bound is required; each function has finite slope.
    """
    xs=tuple(map(Q,xs))
    if any(x<0 or x>1 for x in xs):
        raise ValueError("query outside domain")
    gap=min((x for x in xs if x>0),default=F(1))
    return tuple(((-1/u,F(1)),(F(0),F(0))) for u in (gap/2,gap/3))


if __name__=="__main__":
    tiny=F(1,2**100)
    f=((F(0),F(0)),(F(1,3),tiny-F(1,6)),(F(1),-F(1,2)))
    z=recover(lambda x:envelope(f,x),endpoint_lines=(f[0],f[-1]))
    print("lines",z.lines,"\nknots",z.knots,"\nqueries",len(z.queries))
