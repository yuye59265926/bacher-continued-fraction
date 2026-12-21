"""A371: rational affine target path with n-1 exact support switches.
Two cancelling square blocks per basis term, one weak terminal chord.
Certifies sample signs using integer-sqrt intervals; standard library only.
"""
from fractions import Fraction as F
from math import isqrt

def solve(A,b):
    n=len(b)
    M=[list(map(F,r))+[F(v)] for r,v in zip(A,b)]
    for j in range(n):
        k=next((i for i in range(j,n) if M[i][j]),None)
        if k is None:
            return None
        M[j],M[k]=M[k],M[j]
        z=M[j][j];M[j]=[v/z for v in M[j]]
        for i in range(n):
            if i!=j and M[i][j]:
                z=M[i][j];M[i]=[x-z*y for x,y in zip(M[i],M[j])]
    return tuple(row[-1] for row in M)

def bracket_g(t,rate,bits):
    """Exact lower/upper of sqrt(1+3(rate*t)^2)-1 from integer sqrt."""
    s=1+3*(rate*F(t))**2
    scale=1<<bits
    k=isqrt((s.numerator<<(2*bits))//s.denominator)
    q=F(k,scale)
    return q-1,(q if q*q==s else F(k+1,scale))-1

def sign_box(coeff,t,bits):
    lo=hi=F(0)
    for i,c in enumerate(coeff,1):
        p,q=bracket_g(t,i,bits)
        lo+=c*(p if c>=0 else q)
        hi+=c*(q if c>=0 else p)
    return lo,hi

def design(n,first=1,max_bits=4096):
    """n basis terms; n alternating certified samples in a small fixed interval.
    Returns rational graph data, slopes, sign boxes and stability parameter.
    """
    if not isinstance(n,int) or n<2 or first not in (-1,1):
        raise ValueError("n>=2 and first sign +/-1")
    T=F(1,4*n)
    ts=tuple(T*F(i+1,n+1) for i in range(n))
    sig=tuple(first*(-1)**i for i in range(n))
    bits=32
    while bits<=max_bits:
        A=[[bracket_g(t,i,bits)[0] for i in range(1,n+1)] for t in ts]
        c=solve(A,sig)
        if c is not None:
            I=tuple(sign_box(c,t,bits) for t in ts)
            if all((s>0 and p>F(1,2)) or (s<0 and q<-F(1,2)) for s,(p,q) in zip(sig,I)):
                break
        bits*=2
    else:
        raise ValueError("certified interpolation exceeds requested bit budget")
    vertices=6*n+1
    mu=F(1,16*vertices*(vertices-1)**2)
    eps=mu/(100*max(F(1),sum(abs(x) for x in c)))
    E=[];W=[];L=[];K=[];i=0
    for j,v in enumerate(c,1):
        for scale,tags in ((3*(1+eps*v),(1,-1,1,-1)),(F(3,2),(1,1,-1,-1))):
            E.extend(((i,i+1),(i+1,i+3),(i,i+2),(i+2,i+3)))
            W.extend([F(3)/(2*scale)]*4)
            L.extend([scale/2]*4)
            K.extend(scale*t*j/2 for t in tags)
            i+=3
    E.append((0,vertices-1));W.append(F(0));K.append(F(0))
    L.append(3*n+2*eps*sum(c))
    return dict(n=n,vertices=vertices,edges=tuple(E),weights0=tuple(W),targets0=tuple(L),
                slopes=tuple(K),T=T,samples=ts,signs=sig,certificates=I,bits=bits,
                coefficients=c,epsilon=eps,mu=mu)

if __name__=="__main__":
    a=design(5)
    print("finite exact switching count",a["n"]-1,"samples",a["samples"],
          "certified signs",a["signs"])
