"""A379: exact lens compiler for the mirrored two-cherry tree.

Physical metric is dx^2 + weight*dy^2. The left midpoint is (0,0),
its leaf offsets are +(a,b), -(a,b); the right leaves are their mirror
in x=H/2. Four arms have length 1; the interior tree edge has length t.
"""
from fractions import Fraction as F


def model(a,b,H,t,weight=1):
    a,b,H,t,w=map(F,(a,b,H,t,weight))
    if min(a,b,H,t)<0 or w<=0:
        raise ValueError("use nonnegative geometry and positive metric weight")
    return dict(a=a,b=b,H=H,t=t,w=w)


def square(data,x,y):
    return (x[0]-y[0])**2+data["w"]*(x[1]-y[1])**2


def leaves(data):
    a,b,H=(data[k] for k in ("a","b","H"))
    return ((-a,-b),(a,b),(H+a,-b),(H-a,b))


def admissible(data):
    """Boundary is 1-Lipschitz for the declared tree metric."""
    x=leaves(data); t=data["t"]
    return all(square(data,a,b)<=(2 if i//2==j//2 else 2+t)**2
               for i,a in enumerate(x) for j,b in enumerate(x) if i<j)


def feasible(data,radius):
    """Exact decision at a rational multiplier, without computing a radical."""
    a,b,H,t,w=(data[k] for k in ("a","b","H","t","w"))
    l=F(radius); s=a*a+w*b*b
    if l<0 or l*l<s:
        return False
    k=H-l*t
    if k<=0:
        return True
    if l*a>=s:
        return k<=2*(l-a)
    return s*k*k<=4*w*b*b*(l*l-s)


def witness(data,radius):
    """Give an exact rational minimizing-side placement at a feasible radius."""
    a,b,H,t,w=(data[k] for k in ("a","b","H","t","w"))
    l=F(radius)
    if not feasible(data,l):
        return None
    x=max(F(0),(H-l*t)/2); s=a*a+w*b*b
    if x==0:
        y=F(0)
    elif l*a>=s:
        y=-b*x/(l-a)
    else:
        y=-a*x/(w*b)
    left,right=(x,y),(H-x,y)
    P=leaves(data)
    assert square(data,left,right)<=(l*t)**2
    assert all(square(data,p,left if i<2 else right)<=l*l for i,p in enumerate(P))
    return left,right


def minimum_interval(data,steps=48):
    """Certified rational bracket; assumes boundary admissible."""
    if not admissible(data) or steps<1:
        raise ValueError("admissible boundary and positive number of steps needed")
    if feasible(data,0):
        return F(0),F(0)
    lo,hi=F(0),F(2)
    assert feasible(data,hi)
    for _ in range(steps):
        m=(lo+hi)/2
        if feasible(data,m):
            hi=m
        else:
            lo=m
    return lo,hi


def sharp():
    """Critical reflected quartet; length multiplier 27/23 exactly."""
    return model(F(1,3),F(2,3),F(7,3),1,weight=2)


def proper_triple(omitted):
    """For the sharp data, three-leaf extension with squared multiplier <=33/25."""
    d=sharp(); P=leaves(d)
    if omitted in (0,1):
        q=proper_triple(omitted+2)
        return tuple((d["H"]-x,y) for x,y in reversed(q))
    if omitted not in (2,3):
        raise ValueError("omit one of four leaves")
    L=(F(8,15),F(-2,15)); p=P[5-omitted]
    return L,((L[0]+p[0])/2,(L[1]+p[1])/2)
