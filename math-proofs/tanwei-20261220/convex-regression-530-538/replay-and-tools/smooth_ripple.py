"""Rational C2 ripple jets and a core/outer Schur bound (standard library).

profile N Y Z: exact jet [value, Y, Z, YY, YZ, ZZ] in normalized
coordinates. The compact support is [0,1] x [-2,2]. A half-width core
|Z|<=1 has P_ZZ equal to its horizontal cutoff, not just a lower bound.

cap my mz d C: safe amplitude for a Hessian after diagonal rescaling:
  baseline diag >= (my,0) in the core, >= (my,mz) outside;
  perturbation per unit amplitude: |YY| <= C everywhere,
  core ZZ >= d*chi, |YZ| <= C*sqrt(chi);
  outside |ZZ|,|YZ| <= C. The baseline must be diagonal (or have
  been reduced by retaining a diagonal lower bound in Loewner order).
The function does not infer these assumptions from sampled matrices.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
import json


def step(u):
    """Quintic smoothstep clipped to [0,1]; exact value and two derivatives."""
    u=Q(u)
    if u<=0:
        return Q(0),Q(0),Q(0)
    if u>=1:
        return Q(1),Q(0),Q(0)
    return (u**3*(10-15*u+6*u*u),30*u*u*(1-u)**2,60*u*(1-u)*(1-2*u))


def plate(u):
    """C2 unit plateau on [1/4,3/4], supported on [0,1]."""
    u=Q(u)
    if u<=Q(1,2):
        f,g,h=step(4*u)
        return f,4*g,16*h
    f,g,h=step(4*(1-u))
    return f,-4*g,16*h


def wave(u):
    """C2 period-two wave, with alternating +/-1 and zero slope at integers."""
    u=Q(u)
    k=u.numerator//u.denominator
    f,g,h=step(u-k)
    s=-1 if k%2 else 1
    return s*(1-2*f),-2*s*g,-2*s*h


def cutoff(z):
    z=Q(z)
    h,j,k=step(abs(z)-1)
    s=-1 if z<0 else 1
    return 1-h,-s*j,-k


def _prod(a,b):
    x,u,v=a
    y,j,k=b
    return x*y,u*y+x*j,v*y+2*u*j+x*k


def profile(N,Y,Z):
    """Jet in the normalized variables, not in physical y,z."""
    n=Q(N)
    if n.denominator!=1 or n<1:
        raise ValueError("N must be a positive integer")
    Y,Z=Q(Y),Q(Z)
    chi=plate(Y)
    w,w1,w2=wave(4*n*(Y-Q(1,4)))
    chi_w=_prod(chi,(w,4*n*w1,16*n*n*w2))
    psi=_prod(cutoff(Z),(Z*Z/2,Z,Q(1)))
    xi=_prod(cutoff(Z),(Z,Q(1),Q(0)))
    def inner(i,j):
        return chi[i]*psi[j]+chi_w[i]*xi[j]/4
    return tuple(inner(i,j) for i,j in ((0,0),(1,0),(0,1),(2,0),(1,1),(0,2)))


def amplitude_cap(my,mz,d,C):
    my,mz,d,C=map(Q,(my,mz,d,C))
    if min(my,mz,d)<=0 or C<0:
        raise ValueError("need positive diagonal/core caps and C >= 0")
    if not C:
        return None
    return min(min(my,mz)/(4*C), my*d/(4*C*C))


def main():
    a=ArgumentParser(description=__doc__)
    a.add_argument("mode",choices=("profile","cap"))
    a.add_argument("args",nargs="+")
    b=a.parse_args()
    try:
        if b.mode=="profile" and len(b.args)==3:
            print(json.dumps([str(v) for v in profile(*b.args)]))
        elif b.mode=="cap" and len(b.args)==4:
            c=amplitude_cap(*b.args)
            print(c if c is not None else "unbounded")
        else:
            a.error("wrong number of arguments")
    except (ValueError,ZeroDivisionError) as exc:
        a.error(str(exc))


if __name__=="__main__":
    main()
