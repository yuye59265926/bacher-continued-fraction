"""Author replay for #537. Put A60 beside this file as smooth_ripple.py.
Exact Fraction arithmetic. Finite semialgebraic witness brackets do not
prove the infinite-block or all-real-p statements.
"""
from fractions import Fraction as Q
from contextlib import redirect_stdout
from io import StringIO
from itertools import product
import json
import sys

from smooth_ripple import amplitude_cap, cutoff, main, plate, profile, step, wave

C=2**16
rho=Q(1,4)


def constants(p,k):
    R=Q(1,2**(2*k))
    N=2**((k*p+p-3)//(p-2))
    delta=Q(1,2**k)/N
    d=Q(1,2**p)
    a=d/(16*C*C)
    assert a<=amplitude_cap(1,d,1,C)
    assert R**(p-1)/2**(p-2)<=delta**(p-2)<=R**(p-1)
    return R,N,delta,a


def mesh(p,k):
    R,N,delta,a=constants(p,k)
    n=0
    A=a*R**(p-1)*delta**2
    ys={Q(-1,16), Q(0), Q(1,200), Q(1,8), Q(1,4), Q(3,8),
        Q(1,2),Q(3,4),Q(7,8),Q(199,200),Q(1),Q(17,16)}
    ys.update(Q(1,4)+Q(j,32*N) for j in range(-13,14))
    for Y,Z in product(sorted(ys),map(lambda i:Q(i,8),range(-18,19))):
        v,fy,fz,yy,yz,zz=profile(N,Y,Z)
        y=R*(1+Y);z=delta*Z
        ch=plate(Y)[0]
        assert abs(yy)<=C*N*N and abs(yz)<=C*N
        if abs(Z)<=1:
            assert zz==ch and yz*yz<=C*C*N*N*ch
        else:
            assert abs(zz)<=C
        # Test the stronger assertion f minus half the baseline is convex.
        a11=Q(p*(p-1),2)*abs(y)**(p-2)+A*yy/R**2
        a22=Q(p*(p-1),2)*abs(z)**(p-2)+A*zz/delta**2
        a12=A*yz/(R*delta)
        assert min(a11,a22)>=0 and a11*a22>=a12*a12
        n+=1
    return n


def increasing_root(fun,lo,hi,iterations=64):
    assert fun(lo)<=0<=fun(hi)
    for _ in range(iterations):
        mid=(lo+hi)/2
        s=fun(mid)
        if not s:
            return mid,mid
        if s>0:
            hi=mid
        else:
            lo=mid
    return lo,hi


def witnesses(p,k):
    R,N,delta,a=constants(p,k)
    A=a*R**(p-1)*delta**2
    selected=sorted({0,1,2,N-1,N,N+1,2*N-2,2*N-1,2*N})
    prev=None
    n=0
    for j in selected:
        Y=Q(1,4)+Q(j,4*N)
        y=R*(1+Y)
        ry=p*y**(p-1)/(1-y)
        assert plate(Y)==(1,0,0) and wave(j)==((-1)**j,0,0)
        rt=lambda b: p*delta**(p-2)*b**(p-1)+(ry+a*R**(p-1))*b-a*R**(p-1)*rho
        L,U=increasing_root(rt,Q(0),rho,80)
        assert U<=rho and L>=a*rho/(p+2*p*2**(p-1)+2)
        assert rt(L)<=0<=rt(U)
        sig=-((-1)**j)
        for b in (L,U):
            w,hy,hz,_,_,_=profile(N,Y,sig*b)
            assert hy==0 and hz==sig*(b-rho)
            assert w==b*b/2-rho*b
        fl=y**p+delta**p*L**p+A*(L*L/2-rho*U)
        fu=y**p+delta**p*U**p+A*(U*U/2-rho*L)
        assert 0<fl<=fu<Q(1,8)
        err=R**p/(8*N*N)
        assert y**p-err<=fl<=fu<=y**p+err
        xl,_=increasing_root(lambda x:2*x-x*x-fl,fl/2,fl)
        _,xu=increasing_root(lambda x:2*x-x*x-fu,fu/2,fu)
        rl,ru=ry/(2*(1-xl)),ry/(2*(1-xu))
        assert xu*ru<Q(1,2)
        bounds=[((xl+s)*rl/(1-xl*rl),(xu+s)*ru/(1-xu*ru)) for s in (0,1)]
        if prev:
            old_j,old_fl,old_fu,old_bounds,old_sign=prev
            assert old_fu<fl
            assert all(earlier[1]<later[0] for earlier,later in zip(old_bounds,bounds))
            if j==old_j+1:
                assert old_sign==-sig
        prev=(j,fl,fu,bounds,sig)
        n+=1
    # The full block has 2N intervals and d_z is at least 2 b*delta.
    b=a*rho/(p+2*p*2**(p-1)+2)
    assert (4*N*b*delta)**2==16*b*b*R
    return n


def seams_and_cli():
    assert step(0)==(0,0,0) and step(1)==(1,0,0)
    assert plate(0)==(0,0,0) and plate(1)==(0,0,0)
    for z in (-2,2):
        assert cutoff(z)==(0,0,0)
    n=0
    for k in range(-10,11):
        assert wave(k)==((-1 if k%2 else 1),0,0)
        n+=1
    argv=sys.argv
    try:
        for args,target in [
            (["profile","8","1/4","0"],["0","0","1/4","0","0","1"]),
            (["cap","1","1/16","1","8"],"1/512"),
        ]:
            sys.argv=["smooth_ripple.py",*args]
            out=StringIO()
            with redirect_stdout(out):
                main()
            text=out.getvalue().strip()
            assert (json.loads(text) if isinstance(target,list) else text)==target
    finally:
        sys.argv=argv
    return n,2


if __name__=="__main__":
    blocks=list(product((3,4,5,8,12),(3,4,7,11)))
    print(f"{sum(mesh(p,k) for p,k in blocks)} rational profile/Hessian checks")
    print(f"{sum(witnesses(p,k) for p,k in blocks)} algebraic alternating minimizer brackets; {len(blocks)} full-block lower certificates")
    print("%d alternating seam jets; %d CLI modes"%seams_and_cli())
