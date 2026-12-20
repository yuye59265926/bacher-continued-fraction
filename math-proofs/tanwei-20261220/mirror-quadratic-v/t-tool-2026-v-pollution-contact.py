"""A248: certified limiting mirrored-V bottleneck coefficient with atom jumps.

contact_bracket(s,b,bottlenecks) where each row is (u,a_left,a_right,P,m).
u is the bottleneck radius; P is pollution probability strictly below u;
m is its atom at u. Give only the finitely many maximal-order sites, with
common integer s>=3. Coefficients/radii/masses/b are exact rational values.
The result certifies the rescaled limit, NOT a distance bound at finite t.
Stdlib only. No package dependence on the previous A247 implementation.
"""
from fractions import Fraction as F
from functools import lru_cache

def rat(x):
    if isinstance(x,float):raise TypeError("use Fraction, integer or rational string")
    return F(x)

@lru_cache(maxsize=20000)
def root_bounds(x,n,bits=42):
    x=rat(x)
    if x<0 or n<1 or bits<1:raise ValueError("nonnegative root inputs only")
    N=x.numerator<<(n*bits);D=x.denominator
    v=N//D
    lo,hi=0,1<<((v.bit_length()+n-1)//n)
    if v==0: lo,hi=0,1
    else:
        while hi-lo>1:
            m=(lo+hi)//2
            if m**n<=v:lo=m
            else:hi=m
    # Allow exact power equal to old high bound if it happens.
    if hi**n*D==N:lo=hi
    scale=1<<bits
    return F(lo,scale),F(lo,scale) if lo**n*D==N else F(lo+1,scale)

@lru_cache(maxsize=64)
def universal_integrals(s,subdiv=16,tail_cut=6,bits=42):
    if type(s) is not int or s<3 or type(subdiv) is not int or subdiv<1: 
        raise ValueError("integer s>=3 and positive subdivisions required")
    if type(tail_cut) is not int or tail_cut<0:raise ValueError("nonnegative tail power required")
    # T=integral ((x+1)**(1/s)-x**(1/s))**2, decreasing.
    xx=[F(0)]+[F(2)**i for i in range(-5,tail_cut+1)]
    T0=T1=F(0)
    def diff(x):
        a,b=root_bounds(x+1,s,bits);c,d=root_bounds(x,s,bits)
        return max(F(0),a-d)**2,(b-c)**2
    for l,r in zip(xx,xx[1:]):
        w=(r-l)/subdiv
        for j in range(subdiv):
            T0+=w*diff(l+(j+1)*w)[0]
            T1+=w*diff(l+j*w)[1]
    X=xx[-1]
    l,_=root_bounds(X**(s-2),s,bits)
    _,u=root_bounds((X+1)**(s-2),s,bits)
    T0+=1/(s*(s-2)*u)
    T1+=1/(s*(s-2)*l)
    # I=integral (x(1-x))**(1/s); double its increasing half.
    I0=I1=F(0); d=F(1,2*subdiv)
    for j in range(subdiv):
        a,b=j*d,(j+1)*d
        I0+=2*d*root_bounds(a*(1-a),s,bits)[0]
        I1+=2*d*root_bounds(b*(1-b),s,bits)[1]
    return (T0,T1),(I0,I1)

def core_bracket(s,a_left,a_right,subdiv=16,tail_cut=6,bits=42):
    a,b=rat(a_left),rat(a_right)
    if a<=0 or b<=0:raise ValueError("local density constants must be positive")
    T,I=universal_integrals(s,subdiv,tail_cut,bits)
    A=root_bounds(s/a,s,bits); B=root_bounds(s/b,s,bits)
    p=F(s+2,s)
    return tuple((A[i]**2+B[i]**2)*(T[i]+1/p)+2*A[i]*B[i]*I[i] for i in (0,1))


@lru_cache(maxsize=64)
def beta_bracket(s,subdiv=48,bits=42):
    """Euler B(1/s,1-2/s), with the singular weights integrated exactly."""
    if type(s) is not int or s<3 or type(subdiv) is not int or subdiv<1:
        raise ValueError("positive subdivisions and integer s>=3 required")
    lo=hi=F(0)
    def power(x,m):
        return root_bounds(x**m,s,bits)
    def inverse(x,m):
        a,b=power(x,m)
        if a==0:raise ArithmeticError("insufficient root precision")
        return 1/b,1/a
    for j in range(subdiv):
        x,y=F(j,2*subdiv),F(j+1,2*subdiv)
        for m,n in ((1,2),(s-2,s-1)):
            a,b=power(x,m);c,d=power(y,m)
            wl,wh=F(s,m)*max(F(0),c-b),F(s,m)*(d-a)
            L,_=inverse(1-x,n);_,H=inverse(1-y,n)
            lo+=wl*L;hi+=wh*H
    return lo,hi

def side_brackets(s,a_left,a_right,subdiv=24,bits=42):
    a_left,a_right=rat(a_left),rat(a_right)
    whole=core_bracket(s,a_left,a_right,subdiv,6,bits)
    p=F(s+2,s)
    B=root_bounds(s/a_left,s,bits)
    beta=beta_bracket(s,subdiv,bits)
    left=tuple(B[i]**2*beta[i]/(s*p) for i in (0,1))
    right=max(F(0),whole[0]-left[1]),whole[1]-left[0]
    return left,right

def solve_grid(s,b,model,grid=96,bits=42):
    """Model rows (u,P,m,Kminus_bounds,Kplus_bounds). Returned bounds
    include continuous-grid rounding error; grid_profile is just a witness."""
    if type(s) is not int or s<3 or type(grid) is not int or grid<1:
        raise ValueError("need integer s>=3 and positive grid size")
    b=rat(b)
    if b<0:raise ValueError("b=angular comparison parameter must be nonnegative")
    model=tuple((rat(u),rat(P),rat(a),tuple(map(rat,L)),tuple(map(rat,R)))
                for u,P,a,L,R in model)
    if not model:raise ValueError("need a nonempty model")
    last=F(0); previous=F(0);xs=[]
    for u,P,a,L,R in model:
        if not(u>last and previous<=P<=P+a<=1):
            raise ValueError("radii and pollution cumulatives inconsistent")
        if any(not 0<=lo<=hi for lo,hi in (L,R)):
            raise ValueError("coefficient interval inconsistent")
        xs.append(b*(u*u-last*last));last=u;previous=P+a
    p=F(s+2,s)
    caps=tuple(sorted({F(i,grid) for i in range(grid+1)}|{P for u,P,a,L,R in model}))
    dp=[(F(0),F(0),())]*len(caps)
    round_error=F(0)
    for (_,P,a,L,R),x in zip(model,xs):
        new=[]; lo_best=None;hi_best=None;best_path=()
        round_error+=(p*(L[1]+R[1])+x)/grid
        for j,u in enumerate(caps):
            prev=dp[j]
            if prev is not None:
                yl,yr,pp=prev
                if lo_best is None or yl<lo_best:lo_best=yl
                if hi_best is None or yr<hi_best:hi_best,best_path=yr,pp
            if u<P or lo_best is None:
                new.append(None);continue
            l=root_bounds((u-P)**(s+2),s,bits)
            r=root_bounds(max(F(0),u-P-a)**(s+2),s,bits)
            row=tuple(L[i]*l[i]+R[i]*r[i]-x*u for i in (0,1))
            new.append((lo_best+row[0],hi_best+row[1],best_path+(u,)))
        dp=new
    good=[z for z in dp if z is not None]
    dl=min(z[0] for z in good)
    _,dh,path=min(good,key=lambda z:z[1])
    exterior=b*last*last
    return {"lo":max(F(0),exterior+dl-round_error),"hi":exterior+dh,
            "grid_profile":path,"round_error":round_error}

def contact_bracket(s,b,bottlenecks,grid=96,subdiv=24,bits=42):
    model=[]
    for u,a_left,a_right,P,m in bottlenecks:
        L,R=side_brackets(s,a_left,a_right,subdiv,bits)
        model.append((u,P,m,L,R))
    r=solve_grid(s,b,model,grid,bits)
    r["side_coefficients"]=tuple(z[3:] for z in model)
    return r

def escape_modes(s,b,u,a_left,a_right,grid=96,subdiv=24,bits=42):
    """One site, one moving atom: escapes inward, fixed at site, escapes outward.
    The micro offsets must tend to -infinity, zero, +infinity, respectively;
    all three pollution measures have the same weak limit."""
    L,R=side_brackets(s,a_left,a_right,subdiv,bits)
    K=core_bracket(s,a_left,a_right,subdiv,6,bits)
    return {label:solve_grid(s,b,[(u,F(0),m,core,(F(0),F(0)))],grid,bits)
            for label,m,core in (("inward",F(1),(F(0),F(0))),
                                 ("at_site",F(1),L),("outward",F(0),K))}
