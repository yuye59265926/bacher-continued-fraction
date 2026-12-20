"""A188: exact 2D angle witnesses and their true matrix ribbon multiplier."""
from fractions import Fraction as Q
from math import factorial

def angular_lift_factor(kappa,r):
    """#665 multiplier for r genuine angular coordinates."""
    k=Q(kappa)
    if not 0<=k<=1 or not isinstance(r,int) or r<1:
        raise ValueError("bad matrix coefficient or angular dimension")
    return 2*(1-k*k/3)*factorial(3)*factorial(r)/factorial(r+3)

def true_normal_ribbon_integral(kappa,alpha,beta,lower,upper,projected_first):
    """Integrate matrix determinant over one *actual* normal slope interval.

    [lower,upper] is the true conditional auxiliary fiber at projected
    slope q, not a separate marginal. projected_first is the coordinate
    of q entering the second traceless matrix label.
    """
    k,A,B,L,U,p=map(Q,(kappa,alpha,beta,lower,upper,projected_first))
    if not 0<=k<=1 or min(A,B)<0 or U<L:
        raise ValueError("bad normal coordinates")
    if max(L*L,U*U)+p*p>B*B:
        raise ValueError("conditional auxiliary slope violates its unit bound")
    lower,upper=L-A,U+A
    return ((A+B)**2-k*k*p*p)*(upper-lower)-k*k*(upper**3-lower**3)/3

def affine_hinge_angle(box,ridge,hinge,scales=(1,1)):
    """H_2 of a scaled rank-one quadratic and scaled affine positive part.

    box is ((xmin,xmax),(ymin,ymax)), ridge is (c1,c2), hinge is
    (a1,a2,b) for (a1*x+a2*y-b)_+. The exact output describes the
    pushforward of uniform length in the returned free coordinate.
    """
    box=tuple(tuple(map(Q,w)) for w in box)
    c=tuple(map(Q,ridge))
    a1,a2,b=map(Q,hinge)
    a=(a1,a2)
    s1,s2=map(Q,scales)
    if len(box)!=2 or any(len(w)!=2 or w[0]>=w[1] for w in box):
        raise ValueError("require a nonempty 2D open rectangle")
    if len(c)!=2 or min(s1,s2)<0:
        raise ValueError("invalid ridge or nonnegative scaling")
    cross=c[0]*a2-c[1]*a1
    if cross==0 or s1==0 or s2==0:
        return None
    dep=1 if a2 else 0
    free=1-dep
    L,U=box[free]
    linear=-a[free]/a[dep]
    intercept=b/a[dep]
    if not linear:
        if not box[dep][0]<intercept<box[dep][1]:
            return None
    else:
        i,j=sorted((q-intercept)/linear for q in box[dep])
        L,U=max(L,i),min(U,j)
        if L>=U:
            return None
    mapping=[None,None]
    mapping[free]=(Q(0),Q(1)) # intercept, slope
    mapping[dep]=(intercept,linear)
    return {"free_coordinate":free,"interval":(L,U),"coordinate_map":tuple(mapping),
            "density":s1*s2*cross*cross/(2*abs(a[dep]))}

def hinge_coordinate_marginals(geometry):
    if geometry is None:
        return (None,None)
    L,U=geometry["interval"]
    d=geometry["density"]
    result=[]
    for b,a in geometry["coordinate_map"]:
        if a:
            result.append((tuple(sorted((b+a*L,b+a*U))),d/abs(a)))
        else:
            result.append(((b,),d*(U-L)))
    return tuple(result)

if __name__=="__main__":
    box=((1,2),(1,2))
    d=affine_hinge_angle(box,(1,0),(-1,1,0),(Q(1,10),)*2)
    a=affine_hinge_angle(box,(1,0),(1,1,3),(Q(1,10),)*2)
    assert d["coordinate_map"]!=a["coordinate_map"]
    assert hinge_coordinate_marginals(d)==hinge_coordinate_marginals(a)==(((1,2),Q(1,200)),)*2
    assert angular_lift_factor(1,2)==Q(2,15)
    print("A188 genuine coupled angle minimal controls: OK")
