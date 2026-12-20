"""A249: certified mirrored-V limiting costs with unequal side loss orders.

Rows for mixed_bracket: (u, s_left, a_left, s_right, a_right, P, m),
where P is fixed pollution probability before u and m at u. Positive integer
orders, strongest S>2, finite rational angular limit b. All bounds are for
the asymptotic coefficient, not finite-t distances. Standard library only.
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


def one_side_core(s,a,subdiv=32,bits=42):
    a=rat(a)
    if a<=0:raise ValueError("positive density coefficient required")
    beta=beta_bracket(s,subdiv,bits)
    B=root_bounds(s/a,s,bits)
    return tuple(B[j]**2*beta[j]/(s+2) for j in (0,1))

def mixed_bracket(b,rows,grid=128,subdiv=32,bits=42):
    rows=tuple((rat(u),sl,rat(al),sr,rat(ar),rat(P),rat(m))
               for u,sl,al,sr,ar,P,m in rows)
    if not rows:raise ValueError("at least one site required")
    x=prev=F(0)
    for u,sl,al,sr,ar,P,m in rows:
        if not(u>x and prev<=P<=P+m<=1 and min(al,ar)>0 
               and type(sl) is int and type(sr) is int and min(sl,sr)>=1):
            raise ValueError("invalid ordered rows, integer orders, or contamination")
        x=u;prev=P+m
    S=max(max(z[1],z[3]) for z in rows)
    if S<=2:raise ValueError("strongest integer order must exceed 2")
    model=[]
    Z=(F(0),F(0))
    for u,sl,al,sr,ar,P,m in rows:
        if sl<S and sr<S:continue
        if sl==sr==S:L,R=side_brackets(S,al,ar,subdiv,bits)
        elif sl==S:L,R=one_side_core(S,al,subdiv,bits),Z
        else:L,R=Z,one_side_core(S,ar,subdiv,bits)
        model.append((u,P,m,L,R))
    out=solve_grid(S,b,model,grid,bits)
    out["order"]=S
    out["active_sites"]=tuple(u for u,P,m,L,R in model)
    out["side_coefficients"]=tuple((L,R) for _,_,_,L,R in model)
    return out

def orientation_bracket(b,u,s_deep,a_deep,s_shallow,a_shallow,
                        left_inverse_integral=None,grid=128,subdiv=32,bits=42):
    """Single bottleneck, pollution atom at u, b>0. Compares a deep-left
    orientation and deep-right orientation. For the latter gives the first
    nonzero scale; if shallow order is 1 supply full left integral of 1/f."""
    b,u,a_deep,a_shallow=map(rat,(b,u,a_deep,a_shallow))
    if not(b>0 and u>0 and min(a_deep,a_shallow)>0 and
           type(s_deep) is int and type(s_shallow) is int and
           s_deep>max(2,s_shallow) and s_shallow>=1):
        raise ValueError("need positive b and a strictly deeper integer order >2")
    p=F(s_deep+2,s_deep)
    L=one_side_core(s_deep,a_deep,subdiv,bits)
    x=b*u*u
    def one(K):
        q=x/(p*K)
        if q>=1:return K,K
        a,c=root_bounds(q**s_deep,2,bits)
        return x-(1-1/p)*x*c,x-(1-1/p)*x*a
    Dl,Dh=one(L[0])[0],one(L[1])[1]
    if s_shallow==2:
        right=("h^2 log(1/h)",(1/(2*a_shallow),)*2)
    elif s_shallow>2:
        right=("h^(1+2/s_shallow)",one_side_core(s_shallow,a_shallow,subdiv,bits))
    else:
        I=None if left_inverse_integral is None else rat(left_inverse_integral)
        if I is not None and I<=0:raise ValueError("left inverse integral must be positive")
        right=("h^2",None if I is None else (I,I))
    return {"deep_left":("h^(1+2/s_deep)",(Dl,Dh)),
            "deep_right_at_deep_scale":(F(0),F(0)),"deep_right_next":right}
