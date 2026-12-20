"""A247, certified leading coefficient for mirrored V with interior bottlenecks.

bottleneck_bracket(s,b,bottlenecks) takes integer s>=3, rational b>=0 and
ordered (radius, a_left, a_right) triples with positive entries. Each local
density must be a_side*|u-radius|**(s-1)*(1+o(1)); all bottlenecks have the
same s. This brackets the limiting coefficient at (1-k)/h**(2/s) -> b.
It is not a finite-t distance bound. Standard library, rational outputs.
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

def solve_weights(s,b,radii,K,bits=42):
    """Certified optimum when local coefficients K are given exactly."""
    radii=tuple(map(rat,radii));K=tuple(map(rat,K));b=rat(b)
    if type(s) is not int or s<3 or b<0 or len(radii)!=len(K) or not K:
        raise ValueError("invalid reduced model")
    if any(a>=c for a,c in zip((F(0),)+radii,radii)) or min(K)<=0:
        raise ValueError("strictly ordered positive radii and positive K required")
    p=F(s+2,s)
    X=[(u*u-v*v)*b for v,u in zip((F(0),)+radii,radii)]
    stack=[]
    for i,(k,x) in enumerate(zip(K,X)):
        stack.append((i,i+1,k,x))
        while len(stack)>1:
            a,c,l,x=stack[-2]; _,d,k,y=stack[-1]
            if x*k<=y*l:break
            stack[-2:]=[(a,d,l+k,x+y)]
    lo=hi=b*radii[-1]**2;profile=[]
    for a,c,k,x in stack:
        q=x/(p*k)
        if q>=1:
            lo+=k-x;hi+=k-x;L=H=F(1)
        else:
            L,H=root_bounds(q**s,2,bits)
            lo-=(1-1/p)*x*H;hi-=(1-1/p)*x*L
        profile += [(L,H)]*(c-a)
    return {"lo":max(F(0),lo),"hi":hi,"blocks":tuple((a,c) for a,c,k,x in stack),
            "profile":tuple(profile)}

def bottleneck_bracket(s,b,bottlenecks,subdiv=16,tail_cut=6,bits=42):
    rows=tuple((rat(u),rat(a),rat(c)) for u,a,c in bottlenecks)
    if not rows:raise ValueError("give at least one bottleneck")
    K=tuple(core_bracket(s,a,c,subdiv,tail_cut,bits) for u,a,c in rows)
    r=[u for u,a,c in rows]
    low=solve_weights(s,b,r,[k[0] for k in K],bits)
    high=solve_weights(s,b,r,[k[1] for k in K],bits)
    return {"lo":low["lo"],"hi":high["hi"],"core_bounds":K,
            "runs_at_coefficient_endpoints":(low,high)}
