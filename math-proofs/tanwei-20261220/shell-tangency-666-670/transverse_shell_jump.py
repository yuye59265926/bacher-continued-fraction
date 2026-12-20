"""A192 exact weights for a transverse true angular jump (#669)."""
from fractions import Fraction as Q
from itertools import combinations

def _M(A):
    a,b,c=map(Q,A)
    if min(a,c)<0 or a*c<b*b:
        raise ValueError("phase Hessian is not positive semidefinite")
    return a,b,c

def _D(A,B):
    a,b,c=A
    d,e,f=B
    return (a*f+c*d-2*b*e)/2

def _blend(A,B,u):
    return tuple((1-u)*a+u*b for a,b in zip(A,B))

def transverse_jump_parts(normal_sine,width,normal_curve,aux_curve,traces,aux_trace,lo=0,hi=1):
    """Exact transverse curve density of #669, for actual given data.

    traces holds three pairs of PSD 2x2 triples at lo and hi. aux_trace is
    the fifth trace; the fourth slot's trace is intentionally not used,
    because its color already supplies the real plane jump.
    """
    z,b,k,h,lo,hi=map(Q,(normal_sine,width,normal_curve,aux_curve,lo,hi))
    if not (0<z<=1 and b>0 and k>=0 and h>=0 and 0<=lo<hi):
        raise ValueError("require true transverse regular data and nonnegative geometry")
    A=tuple((_M(a),_M(c)) for a,c in traces)
    V=_M(aux_trace)
    if len(A)!=3:
        raise ValueError("need three shell traces")
    one=two=Q(0)
    for t,w in ((Q(0),Q(1,6)),(Q(1,2),Q(4,6)),(Q(1),Q(1,6))):
        rho=lo+(hi-lo)*t
        M=tuple(_blend(a,c,t) for a,c in A)
        one+=w*rho*k*sum(_D(p,V) for p in M)/30
        two+=w*h*sum(_D(p,q) for p,q in combinations(M,2))/60
    scale=z*b*(hi-lo)
    return {"shell":one*scale,"auxiliary":two*scale,"total":(one+two)*scale}

def cylinder_axis_weight(kappa,upper,jump,aux_radius):
    """Density multiplier of dy dtheta F'' in the #669 cylinder model."""
    k,s,b,g=map(Q,(kappa,upper,jump,aux_radius))
    if not (0<=k<=1 and 0<s<=1 and 0<b<=1 and 0<g<=1):
        raise ValueError("invalid unit-bounded model")
    shell=b*(s*s-2*k*k*g*s**3/3)/20
    aux=b*g*(s-k*k*s**3/3)/20
    return {"shell":shell,"auxiliary":aux,"total":shell+aux}

def cylinder_matrix_interval(kappa,upper,jump,aux_radius,alpha,beta,delta):
    """Ordinary true interval volume per unit dy dtheta dq, before color."""
    k,s,b,g,A,B,D=map(Q,(kappa,upper,jump,aux_radius,alpha,beta,delta))
    cylinder_axis_weight(k,s,b,g)
    if min(A,B,D)<0:
        raise ValueError("use nonnegative combination weights")
    p0,p1=g*D,g*D+A*s
    T=A+B+D
    return b*B*(T*T*(p1*p1-p0*p0)/2-k*k*(p1**4-p0**4)/4)

if __name__=="__main__":
    assert cylinder_axis_weight(1,Q(1,2),1,Q(1,2))=={
        "shell":Q(1,96),"auxiliary":Q(11,960),"total":Q(7,320)}
    print("A192 true circle-stratum weights: OK")
