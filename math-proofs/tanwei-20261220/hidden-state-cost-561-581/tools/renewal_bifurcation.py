"""Exact rational helpers for the quartic renewal bifurcation in #576.

The profile and Sturm/pole comparison are exact for given positive rational
epsilon and S. A pole-order comparison alone is not a global classifier of
HMM realizability outside the proved local neighbourhood. A too-tight
interval returns 'undecided', not a claim of equality or nonrealizability.
The phase-type constructor is independent of this particular family.
"""
from fractions import Fraction as F
from math import prod

MU=F(1,64)
C=(F(-3,10),F(19,50),F(41,50),F(-9,10))


def age_parameters(eps):
    eps=F(eps)
    if eps<=0:
        raise ValueError("need positive epsilon")
    h=-MU/(1-MU)
    rates=tuple(MU*(1+sum(C[d-1]*eps**d for d in range(1,j+1))+
                    (h*C[j]*eps**(j+1) if j<4 else 0)) for j in range(5))
    if not all(0<r<1 for r in rates):
        raise ValueError("age rates outside the positive model")
    Q=[prod(rates[:j],start=F(1)) for j in range(5)]
    weights=Q[:4]+[Q[4]/(1-rates[4])]
    A=sum(weights)
    return rates,tuple(w/A for w in weights)


def observed_zero(eps,n):
    rates,pi=age_parameters(eps)
    if n<0 or type(n)!=int:
        raise ValueError("expected n>=0")
    if n<=4:
        return sum(pi[n:])
    return pi[4]*rates[4]**(n-4)


def profile(eps,S):
    """Return q_s normalized-zero denominator/numerator low-degree first."""
    eps,S=F(eps),F(S)
    if eps<0 or S<=0 or eps*S>=1:
        raise ValueError("expected S>0, epsilon>=0, epsilon*S<1")
    if eps==0:
        den=[F(1),-1-C[0]/S]+[-C[d-1]/S**d for d in range(2,5)]
        return tuple(den),(F(0),F(1))
    s=eps*S
    r,pi=age_parameters(eps)
    B=[sum(pi[d:])/MU**d for d in range(5)]
    b=r[4]/MU
    a=[B[0]*b-B[1]]+[B[d-1]*b-B[d] for d in range(2,5)]
    cs=[B[1]+a[0]/s]+[(1-s)*a[d-1]/s**d for d in range(2,5)]
    den=(F(1),)+tuple(-c for c in cs)
    # initial W_n=q_s(0^n)/MU^n, n=1,...,4, computed before full memory
    V=[F(0)]
    for n in range(1,5):
        V.append(B[n]-(1-s)*sum(V[i]*B[n-i] for i in range(1,n)))
    W=[F(0)]+[V[n]/s**(n-1) for n in range(1,5)]
    num=tuple(sum(den[j]*W[n-j] for j in range(n+1)) for n in range(5))
    return den,num


def residual_zero(eps,S,n):
    if type(n)!=int or n<0:
        raise ValueError("expected n>=0")
    if n==0:
        return F(1)
    D,N=profile(eps,S)
    v=[F(0)]
    for j in range(1,n+1):
        v.append((N[j] if j<len(N) else F(0))-
                 sum(D[d]*v[j-d] for d in range(1,min(j,4)+1)))
    return MU**n*v[n]


def _trim(p):
    while p and not p[-1]:
        p.pop()
    return p


def _rem(p,q):
    p=list(p)
    while len(p)>=len(q):
        d=len(p)-len(q)
        t=p[-1]/q[-1]
        for i,z in enumerate(q):
            p[i+d]-=t*z
        _trim(p)
    return p


def _val(p,x):
    a=F(0)
    for z in p[::-1]:
        a=x*a+z
    return a


def _chain(p):
    out=[p,[i*p[i] for i in range(1,len(p))]]
    while (r:=_rem(out[-2],out[-1])):
        out.append([-x for x in r])
    return out


def _variations(chain,x):
    if x is None:
        v=[p[-1] for p in chain]
    elif x=="-infty":
        v=[p[-1]*(-1)**(len(p)-1) for p in chain]
    else:
        v=[y for p in chain if (y:=_val(p,x))]
    return sum(a*b<0 for a,b in zip(v,v[1:]))


def _bisect(p,a,b,bits):
    z,w=_val(p,a),_val(p,b)
    if z*w>=0:
        raise ValueError("supplied real-root window not sign-separated")
    for _ in range(bits):
        c=(a+b)/2
        v=_val(p,c)
        if not v:
            return c,c
        if v*z>0:
            a,z=c,v
        else:
            b,w=c,v
    return a,b


def pole_order(eps,S,bits=50,windows=None):
    """Exact real-vs-complex modulus comparison of the two near-leading poles.

    Output (verdict, intervals for two real inverse poles, sign interval).
    This requires simple Sturm-separated windows for both real inverse
    poles and exactly one nonreal pair. Denominator residues are not tested.
    """
    if type(bits)!=int or bits<0:
        raise ValueError("expected nonnegative integer refinement")
    D,_=profile(eps,S)
    p=tuple(reversed(D))
    if windows is None:
        windows=((F(97,100),F(103,100)),(F(87,100),F(93,100)))
    wins=[tuple(F(x) for x in w) for w in windows]
    if len(wins)!=2 or not 0<wins[1][0]<wins[1][1]<wins[0][0]<wins[0][1]:
        raise ValueError("expected two disjoint positive windows, larger first")
    st=_chain(p)
    if (_variations(st,"-infty")-_variations(st,None)!=2 or
        any(_variations(st,a)-_variations(st,b)!=1 for a,b in wins) or
        len(st[-1])!=1):
        raise ValueError("not in the certified four-simple-pole pattern")
    (x,y),(u,v)=[_bisect(p,a,b,bits) for a,b in wins]
    L,H=x**3*u-p[0],y**3*v-p[0]
    verdict=("real-larger" if L>0 else "complex-larger" if H<0
             else "tie" if L==H==0 else "undecided")
    return verdict,((x,y),(u,v)),(L,H)


def phase_type(alpha,M,v):
    """For a summable nonnegative exact representation, build a renewal HMM.

    Input gap law is alpha M**n v for n=0,1,... . Requires positive finite
    absorption potential and unit total mass; any dead states should be
    supplied already trimmed. Returns (stationary masses, rows, labels).
    """
    alpha=list(map(F,alpha))
    v=list(map(F,v))
    M=[list(map(F,row)) for row in M]
    n=len(v)
    if (n<1 or len(alpha)!=n or len(M)!=n or any(len(row)!=n for row in M) or
        min(v)<0 or min(alpha)<0 or any(min(row)<0 for row in M)):
        raise ValueError("requires finite nonnegative arrays of matching sizes")
    def solve(a,b):
        a=[list(row)+[x] for row,x in zip(a,b)]
        for j in range(n):
            q=next((q for q in range(j,n) if a[q][j]),None)
            if q is None:
                raise ValueError("singular system")
            a[j],a[q]=a[q],a[j]
            f=a[j][j]
            a[j]=[x/f for x in a[j]]
            for i in range(n):
                if i!=j and (d:=a[i][j]):
                    a[i]=[x-d*y for x,y in zip(a[i],a[j])]
        return [row[-1] for row in a]
    h=solve([[F(i==j)-x for j,x in enumerate(row)] for i,row in enumerate(M)],v)
    if min(h)<=0 or sum(a*b for a,b in zip(alpha,h))!=1:
        raise ValueError("representation has dead states or wrong total mass")
    T=[[x*h[j]/h[i] for j,x in enumerate(row)] for i,row in enumerate(M)]
    a=[v[i]/h[i] for i in range(n)]
    beta=[alpha[i]*h[i] for i in range(n)]
    start=[sum(beta[i]*T[i][j] for i in range(n)) for j in range(n)]
    steps=solve([[F(i==j)-T[j][i] for j in range(n)] for i in range(n)],start)
    mass=1+sum(steps)
    pi=(1/mass,)+tuple(x/mass for x in steps)
    Q=[(sum(beta[i]*a[i] for i in range(n)),)+tuple(start)]
    Q.extend((a[i],)+tuple(T[i]) for i in range(n))
    return pi,tuple(Q),(1,)+(0,)*n


def jet():
    """Exact first derivatives of root tie and its angle.

    Returns (gap_dS,gap_deps,S_tie_prime,angle_tie_prime).
    """
    def add(a,b):
        return a[0]+b[0],a[1]+b[1]
    def mul(a,b):
        return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
    def inv(a):
        z=a[0]**2+a[1]**2
        return a[0]/z,-a[1]/z
    def ev(poly,z):
        x=(F(0),F(0))
        for a in poly[::-1]:
            x=add(mul(x,z),(a,F(0)))
        return x
    D,_=profile(0,1)
    h=-MU/(1-MU)
    # H is minus the epsilon derivative of the characteristic denominator.
    H=[F(0),C[1]] + [C[d-1]*C[0]*(h+d-2) +
                      (C[d] if d<4 else 0)-C[d-1] for d in range(2,5)]
    def local(z):
        Dp=ev([i*D[i] for i in range(1,5)],z)
        return add((F(1),F(0)),inv(Dp)),mul(ev(H,z),inv(mul(z,Dp)))
    Sreal,Ereal=local((F(1),F(0)))
    Sc,Ec=local((F(-3,5),F(4,5)))
    dS,dE=Sc[0]-Sreal[0],Ec[0]-Ereal[0]
    deriv=-dE/dS
    return dS,dE,deriv,Ec[1]+deriv*Sc[1]


def main():
    print("exact jet (gap_S, gap_epsilon, S'_tie, theta'_tie):",*jet())
    e=F(1,10000)
    print("epsilon",e,"S=1-epsilon:",pole_order(e,1-e)[0],
          "S=1:",pole_order(e,1)[0])


if __name__=="__main__":
    main()
