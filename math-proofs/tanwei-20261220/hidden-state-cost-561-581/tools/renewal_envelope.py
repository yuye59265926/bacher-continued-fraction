"""Exact periodic tail approximants for stationary binary renewal laws.

Set T[n]=P(0**n), T[0]=1. The caller supplies certified limiting residue
minima/maxima for T[n]/R**n. The tool solves the tail envelope problem,
preserves a chosen short prefix by two moment adjustments, and constructs
the resulting finite age model. It does not estimate extrema from samples.
"""
from fractions import Fraction as F


def _validate_R(R):
    R=F(R)
    if not 0<R<1:
        raise ValueError("expected 0<R<1")
    return R


def envelope(minima,maxima):
    """Return minimax relative error and one attaining periodic envelope."""
    m=tuple(map(F,minima))
    M=tuple(map(F,maxima))
    if not m or len(m)!=len(M) or any(not 0<a<=b for a,b in zip(m,M)):
        raise ValueError("expected matching positive ordered residue bounds")
    e=max((b-a)/(b+a) for a,b in zip(m,M))
    return e,tuple((1-e)*b for b in M)


def periodic_checks(R,h):
    """Min normalized first and second differences, exact rational."""
    R=_validate_R(R)
    h=tuple(map(F,h))
    if not h or min(h)<=0:
        raise ValueError("expected positive periodic profile")
    p=len(h)
    d=[h[r]-R*h[(r+1)%p] for r in range(p)]
    dd=[d[r]-R*d[(r+1)%p] for r in range(p)]
    return min(d),min(dd)


def _adjust_prefix(prefix,left,right,i,j):
    """Cut at L and replace T_L,T_{L+1}, preserving two moments."""
    T=tuple(map(F,prefix))
    L=len(T)-2
    if L<2 or not 0<=i<j<L or T[0]!=1 or min(T)<=0:
        raise ValueError("need [T_0,...,T_(L+1)] and two distinct positions before L")
    D=[T[n]-2*T[n+1]+T[n+2] for n in range(L)]
    if min(D)<0:
        raise ValueError("original sequence not convex on the supplied prefix")
    left,right=F(left),F(right)
    s0=(T[L]-T[L+1])-(left-right)
    s1=(T[L]-left)+(L-1)*s0
    dy=(s1-i*s0)/(j-i)
    dx=s0-dy
    D[i]+=dx
    D[j]+=dy
    if min(D)<0:
        raise ValueError("chosen two positions cannot absorb moment adjustment")
    out=list(T)
    out[L:L+2]=[left,right]
    for n in range(L-1,-1,-1):
        out[n]=D[n]+2*out[n+1]-out[n+2]
    if out[0]!=1 or min(out)<=0:
        raise ArithmeticError("invalid splice")
    return tuple(out), (dx,dy)


def splice_tail(prefix,R,h,i,j):
    """Attach exact R^n h[n mod q] from L and preserve T_0,...,T_i."""
    R=_validate_R(R)
    h=tuple(map(F,h))
    a,b=periodic_checks(R,h)
    if a<=0 or b<0:
        raise ValueError("periodic tail is not a valid strictly decreasing renewal tail")
    L=len(prefix)-2
    return _adjust_prefix(prefix,R**L*h[L%len(h)],R**(L+1)*h[(L+1)%len(h)],i,j)


def raise_tail_margin(prefix,R,tiny,i,j):
    """Prepare a geometric margin added on the entire tail n>=L.

    Returns changed finite prefix and moment corrections. Beyond the cut,
    use original T_n + tiny*R**n (not a periodic tail unless it already was).
    """
    R,tiny=_validate_R(R),F(tiny)
    if tiny<=0:
        raise ValueError("need strictly positive margin")
    L=len(prefix)-2
    return _adjust_prefix(prefix,F(prefix[L])+tiny*R**L,
                          F(prefix[L+1])+tiny*R**(L+1),i,j)


def blend_window(margined,R,h,begin,end):
    """Finite exact linear ramp: preserve <=begin, use periodic tail >=end."""
    R=_validate_R(R)
    h=tuple(map(F,h))
    if not 0<=begin<end or len(margined)<end+2:
        raise ValueError("need finite values through end+1")
    d1,d2=periodic_checks(R,h)
    if d1<=0 or d2<0:
        raise ValueError("periodic target must satisfy renewal differences")
    out=[]
    for n in range(end+2):
        a=min(F(1),max(F(0),F(n-begin,end-begin)))
        out.append((1-a)*F(margined[n])+a*R**n*h[n%len(h)])
    if out[0]!=1 or any(out[n]<=out[n+1] for n in range(end+1)) or any(
        out[n]-2*out[n+1]+out[n+2]<0 for n in range(end)):
        raise ValueError("ramp not certified; slow it down or increase verified margin")
    return tuple(out)


def age_model(prefix,R,h):
    """Finite stationary deterministic-emitting age chain for a valid splice."""
    R=_validate_R(R)
    h=tuple(map(F,h))
    first,second=periodic_checks(R,h)
    if first<=0 or second<0:
        raise ValueError("invalid periodic tail")
    T=tuple(map(F,prefix))
    L,lenh=len(T)-2,len(h)
    if L<1 or T[0]!=1 or tuple(T[L:])!=(R**L*h[L%lenh],R**(L+1)*h[(L+1)%lenh]):
        raise ValueError("prefix does not meet the periodic tail")
    if any(T[n]<=T[n+1] for n in range(L+1)) or any(
        T[n]-2*T[n+1]+T[n+2]<0 for n in range(L)):
        raise ValueError("wrong finite renewal differences")
    def prob(n):
        return T[n] if n<L else R**n*h[n%lenh]
    rows=[]
    pi=[]
    for j in range(L+lenh):
        b=prob(j)-prob(j+1)
        v=(prob(j+1)-prob(j+2))/b
        if not 0<=v<=1:
            raise ArithmeticError("bad continuation probability")
        rows.append({0:1-v, j+1 if j+1<L+lenh else L:v})
        pi.append(b if j<L else b/(1-R**lenh))
    if sum(pi)!=1:
        raise ArithmeticError("bad stationary normalization")
    return tuple(pi),tuple(rows),(1,)+(0,)*(len(pi)-1)


def reference_zero(n):
    """Critical quartic control from #575; exact T_n."""
    R=F(1,64)
    if n==0:
        return F(1)
    d=(F(1),-F(7,10),-F(19,50),-F(41,50),F(9,10))
    f=[F(1)]
    for j in range(1,n):
        f.append(-sum(d[k]*f[j-k] for k in range(1,min(j,4)+1)))
    return R**n*f[n-1]


def main():
    R=F(1,64)
    e2=F(5,289)
    h=(F(25,8)*(1-e2),)
    old=[reference_zero(n) for n in range(14)]
    new,_=splice_tail(old,R,h,5,6)
    pi,rows,labels=age_model(new,R,h)
    print("exact squared relative floor",e2,"periodic center",h[0])
    print("matches initial zero probabilities through n=5:",old[:6]==list(new[:6]))
    print("one finite matching approximation:",len(pi),"states (not a minimum)")


if __name__=="__main__":
    main()
