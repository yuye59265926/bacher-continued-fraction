"""A197: exact sampled-ray obstructions, not a general support solver."""
from fractions import Fraction as Q
from math import factorial

def _prod(f,g):
    out={}
    for (i,j),a in f.items():
        for (k,l),b in g.items():
            key=i+k,j+l
            out[key]=out.get(key,Q(0))+a*b
    return {k:v for k,v in out.items() if v}

def _power(f,n):
    r={(0,0):Q(1)}
    for _ in range(n):
        r=_prod(r,f)
    return r

def _der(f,axis):
    out={}
    for (i,j),a in f.items():
        k=(i,j)[axis]
        if k:
            out[(i-1,j) if axis==0 else (i,j-1)]=k*a
    return out

def _sum(f,g):
    out=dict(f)
    for k,v in g.items():
        out[k]=out.get(k,Q(0))+v
    return {k:v for k,v in out.items() if v}

def _L1(f):
    return sum((abs(a) for a in f.values()),Q(0))

def _circle_pi(f):
    out=Q(0)
    for (i,j),value in f.items():
        if i%2 or j%2:
            continue
        a,b=i//2,j//2
        out+=2*value*factorial(i)*factorial(j)/(4**(a+b)*factorial(a)*factorial(b)*factorial(a+b))
    return out

def ray_jet_perturbation(rays,order,degree=None):
    """Build the homogeneous polynomial obstruction for rational ray vectors."""
    if not isinstance(order,int) or order<0:
        raise ValueError("nonnegative integral jet order required")
    rays=tuple(tuple(map(Q,r)) for r in rays)
    if not rays or any(len(r)!=2 or not any(r) for r in rays):
        raise ValueError("nonempty list of nonzero rational 2D rays required")
    q=order//2+1
    need=max(4,2*q*len(rays),order+1)
    p=need+(need%2) if degree is None else degree
    if not isinstance(p,int) or p%2 or p<need:
        raise ValueError("degree must be even and large enough for all prescribed jets")
    R={(0,0):Q(1)}
    for x,y in rays:
        R=_prod(R,_power({(1,0):-y,(0,1):x},2*q))
    R=_prod(R,_power({(2,0):Q(1),(0,2):Q(1)},(p-2*q*len(rays))//2))
    return p,R

def angular_certificate(degree,R):
    """R is the *established* nonzero nonnegative homogeneous perturbation.

    Output normalized angle integrals, first derivative in units of
    pi*B(2-2/p,3/2), and a sufficient rational positive epsilon.
    Does not infer positivity of an arbitrary caller-provided polynomial.
    """
    p=degree
    R={xy:Q(v) for xy,v in R.items() if v}
    if not isinstance(p,int) or p<4 or p%2 or not R or any(i+j!=p for i,j in R):
        raise ValueError("invalid homogeneous even-degree data")
    rx,ry=_der(R,0),_der(R,1)
    twist=_sum(_prod({(0,1):Q(-1)},rx),_prod({(1,0):Q(1)},ry))
    I0,I1=_circle_pi(R),_circle_pi(_prod(twist,twist))
    if I0<=0 or I1<0:
        raise ValueError("input violates tested nonnegative angle assumptions")
    hnorm=_L1(_der(rx,0))+2*_L1(_der(rx,1))+_L1(_der(ry,1))
    candidates=[1/_L1(R),Q(p,2)/hnorm]
    if I1:
        candidates.append(p*I0/I1)
    return {"angle_mean_over_pi":I0,"derivative_energy_over_pi":I1,
            "variation_over_pi_beta":8*(p-1)*I0,
            "safe_epsilon":min(candidates)/2}

def exact_degree_obstruction(rays,order,degree):
    """Return None exactly above the homogeneous fixed-degree jet threshold."""
    if not isinstance(order,int) or order<0 or not isinstance(degree,int) or degree<4 or degree%2:
        raise ValueError("bad degree or order")
    lines=set()
    for u,v in rays:
        x,y=Q(u),Q(v)
        if not (x or y):
            raise ValueError("zero ray")
        lines.add((1,y/x) if x else (0,1))
    if not lines:
        raise ValueError("supply at least one projective line")
    d=len(lines)*(order+1)
    if d>degree:
        return None
    R={(degree-d,0):Q(1)}
    for x,y in sorted(lines):
        R=_prod(R,_power({(1,0):-y,(0,1):Q(x)},order+1))
    return R

def signed_angular_variations(degree,R):
    """First and second variation, each in units of pi*B(2-2/p,3/2)."""
    p=degree
    R={xy:Q(v) for xy,v in R.items() if v}
    if not isinstance(p,int) or p<4 or p%2 or not R or any(i+j!=p for i,j in R):
        raise ValueError("bad nonzero homogeneous perturbation")
    twist=_sum(_prod({(0,1):Q(-1)},_der(R,0)),_prod({(1,0):Q(1)},_der(R,1)))
    mean=_circle_pi(R)
    F2=_circle_pi(_prod(R,R))
    G2=_circle_pi(_prod(twist,twist))
    return 8*(p-1)*mean, -Q(8*(p-1),p)*((p-2)*F2+G2)

def hidden_projective_hat(samples):
    """Exact turn fractions (one projective period=pi radians).

    Gives center in largest free gap, raw cap halfwidth, convolution
    halfwidth, open linear-core halfwidth, and outer affected halfwidth.
    No numerical convolution is substituted for the proof.
    """
    samples=sorted(set(Q(t)%1 for t in samples))
    if not samples:
        raise ValueError("provide a nonempty finite angle list")
    gaps=[(y-x,x) for x,y in zip(samples,samples[1:]+[samples[0]+1])]
    gap,L=max(gaps)
    center=(L+gap/2)%1
    raw=gap/8
    smoothing=gap/32
    return {"gap":gap,"center":center,"raw":raw,"smoothing":smoothing,
            "core":raw-smoothing,"outer":raw+smoothing}

if __name__=="__main__":
    p,R=ray_jet_perturbation(((1,0),(0,1),(1,1),(1,-1)),3)
    assert p==16 and angular_certificate(p,R)["safe_epsilon"]>0
    assert hidden_projective_hat((0,Q(1,4),Q(1,2),Q(3,4)))["gap"]==Q(1,4)
    print("A197 finite-ray polynomial and hidden-angle minimal controls: OK")
