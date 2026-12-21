"""A352 | certified inverse edge-effective resistances of a generalized theta.

Input paths[p][i] is an exact positive effective resistance across the
endpoints of genuine edge i of path p. Paths are internally disjoint
and have two common endpoints. At most one one-edge path is allowed.
No unknown-path topology, noise model or nonlinear hardware is assumed.
solve: classifies strict feasible/infeasible or returns unresolved;
resistor_box: rigorous rational bounds on actual positive resistors.
Two-edge-path feasibility, including equality, uses exact rational arithmetic.
Python standard library; no external files.
"""
from fractions import Fraction as F
from math import isqrt

def I(x):
    return F(x),F(x)

def add(a,b):
    return a[0]+b[0],a[1]+b[1]

def sub(a,b):
    return a[0]-b[1],a[1]-b[0]

def mul(a,b):
    q=[x*y for x in a for y in b]
    return min(q),max(q)

def div(a,b):
    if b[0]<=0<=b[1]: raise ValueError("division interval contains zero")
    return mul(a,(1/b[1],1/b[0]))

def total(seq):
    s=I(0)
    for v in seq: s=add(s,v)
    return s

def sqrt_box(x,bits):
    if x<0: raise ValueError("negative radicand")
    u=1<<bits
    k=isqrt((x.numerator*u*u)//x.denominator)
    return F(k,u),F(k,u) if F(k*k,u*u)==x else F(k+1,u)

def limits(path):
    p=tuple(F(x) for x in path)
    if len(p)<2 or min(p)<=0:
        raise ValueError("requires at least two positive edge observations")
    U=sum(p)
    return max(F(0),2*max(p)-U),U

def _pivot(p):
    return max(range(len(p)),key=p.__getitem__)

def _small(r,g,bits):
    lo,hi=g
    # g=w(1-w) in [0,1/4], r in (0,1].
    a=sqrt_box(max(F(0),1-4*r*hi),bits)[0]
    b=sqrt_box(min(F(1),1-4*r*lo),bits)[1]
    return max(F(0),(1-b)/2),(1-a)/2

def _t_of_w(p,j,w,bits):
    g=I(w*(1-w))
    return sub(I(1-w),total(_small(x/p[j],g,bits) for k,x in enumerate(p) if k!=j))

def _target_cmp(p,j,w,T,bits):
    t=_t_of_w(p,j,w,bits)
    f=sub(mul(t,sub(I(1),t)),I(T*w*(1-w)/p[j]))
    if f[0]>0: return 1
    if f[1]<0: return -1
    if f==(0,0): return 0
    return None

def _w_bracket(p,T,steps,bits=28,max_bits=4096):
    j=_pivot(p); left=F(0); right=F(1)
    for _ in range(steps):
        x=(2*left+right)/3; y=(left+2*right)/3
        k=bits; moved=False
        while k<=max_bits and not moved:
            for a in (x,y):
                s=_target_cmp(p,j,a,T,k)
                if s==0: return (a,a)
                if s==1: left=max(left,a); moved=True
                if s==-1: right=min(right,a); moved=True
            k*=2
        if not moved: break
    return left,right

def share_box(path,T,steps=24,bits=32):
    p=tuple(F(x) for x in path); T=F(T); L,U=limits(p)
    if not L<=T<=U:
        raise ValueError("terminal resistance outside the local interval")
    if T==L: return I(0)
    if T==U: return I(1)
    if len(p)==2:
        d=p[0]-p[1]
        return I((T*T-d*d)/(2*U*T-T*T-d*d))
    if min(p)==max(p):
        k=len(p)
        return I((k-1)*T/(k*k*p[0]-T))
    w,v=_w_bracket(p,T,steps,bits)
    j=_pivot(p)
    return (max(F(0),_t_of_w(p,j,v,bits)[0]),
            min(F(1),_t_of_w(p,j,w,bits)[1]))

def _sum_box(paths,T,steps):
    return total(share_box(p,T,steps,bits=max(32,steps)) for p in paths)

def solve(paths,steps=20,cap=192):
    p=[tuple(F(x) for x in row) for row in paths]
    if len(p)<2 or any(not x or min(x)<=0 for x in p):
        raise ValueError("need at least two paths of positive observations")
    direct=[x[0] for x in p if len(x)==1]
    if len(direct)>1: raise ValueError("parallel direct edges nonidentifiable here")
    P=[x for x in p if len(x)>=2]
    L=max(limits(x)[0] for x in P); U=min(limits(x)[1] for x in P)
    T0=direct[0] if direct else L
    if L>=U or (direct and not L<T0<U):
        return {"kind":"infeasible","reason":"local bounds","local":(L,U)}
    j=12
    B=_sum_box(P,T0,j)
    while B[0]<1<=B[1] and j*2<=cap:
        j*=2
        B=_sum_box(P,T0,j)
    if B[0]>=1:
        return {"kind":"infeasible","reason":"shared terminal test","local":(L,U),"sum":B}
    if B[1]>=1:
        return {"kind":"unresolved","reason":"boundary accuracy", "local":(L,U),"sum":B}
    if direct:
        return {"kind":"feasible","terminal":I(T0),"sum":B,"direct":T0}
    left,right=L,U
    for _ in range(steps):
        m=(2*left+right)/3; n=(left+2*right)/3
        j=12; moved=False
        while j<=cap and not moved:
            for a in (m,n):
                S=_sum_box(P,a,j)
                if S==(1,1):
                    return {"kind":"feasible","terminal":I(a),"sum":B}
                if S[1]<1: left=max(left,a); moved=True
                if S[0]>1: right=min(right,a); moved=True
            j*=2
        if not moved: break
    return {"kind":"feasible","terminal":(left,right),"sum":B}

def _path_x(p,E,steps):
    l,r=E
    L,U=limits(p)
    if not L<l<=r<U:
        raise ValueError("refine the terminal bracket first: not strictly local")
    if len(p)==2:
        a=div(sub(I(sum(p)),E),I(2))
        b=div(add(I(p[0]-p[1]),E),I(2))
        c=div(add(I(p[1]-p[0]),E),I(2))
        s=total((mul(a,b),mul(a,c),mul(b,c)))
        return div(s,c),div(s,b)
    if min(p)==max(p):
        k=len(p)
        v=lambda t: (k*k*p[0]-t)/(k*(k-1))
        return ((v(r),v(l)),)*k
    j=_pivot(p)
    w=_w_bracket(p,r,steps)[0]; v=_w_bracket(p,l,steps)[1]
    if not 0<w<=v<1: raise ValueError("refine the local branch before decoding")
    g=(min(w*(1-w),v*(1-v)),
       F(1,4) if w<=F(1,2)<=v else max(w*(1-w),v*(1-v)))
    D=div(I(p[j]),g)
    out=[]
    for i,x in enumerate(p):
        out.append(mul(D,(w,v) if i==j else _small(x/p[j],g,max(32,steps))))
    return tuple(out)

def resistor_box(paths,answer,steps=40):
    if answer["kind"]!="feasible":
        raise ValueError("supply a positive compatibility certificate")
    return tuple((div(I(answer["direct"]),sub(I(1),answer["sum"])),)
                 if len(p)==1 else _path_x(tuple(F(x) for x in p),answer["terminal"],steps)
                 for p in paths)
