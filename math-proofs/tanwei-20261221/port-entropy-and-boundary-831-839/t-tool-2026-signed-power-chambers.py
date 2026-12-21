"""A362: exact signed-monomial chamber evaluator for supplied threshold formula.
A polynomial is [(coefficient,(powers_of_parameters...,power_of_threshold)),...].
You supply the Boolean predicate for F(parameters)>threshold on polynomial signs.
No quantifier elimination and no general finite electrical-network optimizer.
Also includes the exact Gram and exponents for the mixed 3-child port-star.
"""
from fractions import Fraction as F
from decimal import Decimal,localcontext

def group(poly,weight,prefactors):
    a=tuple(map(F,weight));c=tuple(map(F,prefactors))
    g={}
    for coef,powers in poly:
        if len(powers)!=len(a) or len(c)!=len(a):
            raise ValueError("dimension mismatch")
        b=F(coef)
        for v,k in zip(c,powers):
            b*=v**k
        x=sum(t*k for t,k in zip(a,powers))
        g[x]=g.get(x,F(0))+b
    return {x:b for x,b in g.items() if b}

def sign(poly,weight,prefactors):
    g=group(poly,weight,prefactors)
    if not g:
        return 0
    c=g[min(g)]
    return 1 if c>0 else -1

def valuation(rates,prefactors,polynomials,predicate):
    """Return exact t exponent of F(c*t^rates), None if eventually identically 0.
    Assumes predicate known correct, F nonnegative single-valued semialgebraic.
    Returns a certificate containing probes and their eventual truth values.
    """
    a,c=tuple(map(F,rates)),tuple(map(F,prefactors))
    if len(a)!=len(c) or any(x<=0 for x in c):
        raise ValueError("positive prefactors required")
    groups=[tuple(P) for P in polynomials]
    walls=set()
    for Q in groups:
        terms=[(sum(k*v for k,v in zip(m[:-1],a)),m[-1])
               for b,m in Q if b]
        for i,(r,m) in enumerate(terms):
            for s,n in terms[:i]:
                if m!=n:
                    walls.add((s-r)/(m-n))
    w=sorted(walls)
    if w:
        opens=[w[0]-1]+[(a+b)/2 for a,b in zip(w,w[1:])]+[w[-1]+1]
        probes=[q for pair in zip(opens,w) for q in pair]+[opens[-1]]
    else:
        probes=[F(0)]
    truth=tuple(bool(predicate(tuple(sign(P,a+(b,),c+(F(1),)) for P in groups))) for b in probes)
    if any(x and not y for x,y in zip(truth,truth[1:])):
        raise ValueError("not a consistent increasing threshold predicate")
    if not truth[-1]:
        return None,tuple(zip(probes,truth))
    if truth[0]:
        raise ValueError("no finite power threshold found on the supplied walls")
    j=truth.index(True)
    return w[(j-1)//2],tuple(zip(probes,truth))

def threshold_signs(rates,prefactors,exponent,multiplier,polynomials):
    """Eventual signs at the proposed leading-coefficient threshold."""
    ac=tuple(map(F,rates))+(F(exponent),)
    cc=tuple(map(F,prefactors))+(F(multiplier),)
    return tuple(sign(p,ac,cc) for p in polynomials)

def mixed_gram(s,r):
    """Child Gram: base signs (+,-,-); s preserves pair 1,2; r preserves 1,3."""
    s,r=F(s),F(r)
    if min(s,r)<0:
        raise ValueError("nonnegative mixture parameters")
    d=1+s+r
    return ((F(1),-(1+s)/d,-(1+r)/d),
            (-(1+s)/d,F(1),1/d),
            (-(1+r)/d,1/d,F(1)))

def mixed_powers(alpha,beta):
    """s~delta^alpha, r~delta^beta; returns three k exponents and total slope."""
    a,b=F(alpha),F(beta)
    if min(a,b)<=0:
        raise ValueError("positive parameter exponents required")
    q,p=min(F(1),(1+b)/2),min(F(1),(1+a)/2)
    return (max(q,p),q,p),1+max(p,q)+p+q

def mixed_profile(a,b,digits=65):
    """Subcritical profile. Pass limiting shares L2/max(L2,L3), L3/max(...).
    Returns q, k2/L2, k3/L3, k1/max, reduced full objective constant.
    Decimal display, not interval enclosures.
    """
    with localcontext() as c:
        c.prec=digits
        a,b=Decimal(a),Decimal(b)
        if min(a,b)<0 or max(a,b)!=1:
            raise ValueError("nonnegative shares with maximum 1 required")
        if not a:
            w=Decimal(0)
        elif not b:
            w=Decimal(1)
        else:
            lo,hi=Decimal(0),Decimal(1)
            for _ in range(digits*4+10):
                w=(lo+hi)/2
                if w*b*(2-w).sqrt()<(1-w)*a*(1+w).sqrt():
                    lo=w
                else:
                    hi=w
            w=(lo+hi)/2
        q=Decimal(5)/2
        dy=(q*(1+w)).sqrt()/4
        dz=(q*(2-w)).sqrt()/4
        x=a*dy+b*dz
        value=(64*q*x*dy*dz).ln()-4
        return q,dy,dz,x,value

def _rat_sqrt(x):
    from math import isqrt
    x=F(x)
    a,b=isqrt(x.numerator),isqrt(x.denominator)
    if a*a!=x.numerator or b*b!=x.denominator:
        raise ValueError("finite exact bracket requires rational square roots")
    return F(a,b)

def mixed_bracket(delta,s,r,digits=75):
    """Exact (det, penalty, upper gap, weights) for small square-rational windows.
    The interval endpoints are log(det)-penalty + [0,gap]. No rounded log used.
    """
    delta,s,r=F(delta),F(s),F(r)
    if not 0<delta<=F(1,2) or not 0<s<=1 or not 0<r<=1:
        raise ValueError("delta in (0,1/2], s,r in (0,1]")
    L2,L3=1/_rat_sqrt(delta*r),1/_rat_sqrt(delta*s)
    S=1/_rat_sqrt(delta); big=max(L2,L3)
    with localcontext() as cc:
        cc.prec=digits
        D=lambda x:Decimal(x.numerator)/Decimal(x.denominator)
        _,y,z,_,_=mixed_profile(D(L2/big),D(L3/big),digits)
    q=F(5,2);R=q/delta
    k2,k3=F(y)*L2,F(z)*L3
    if 2*(k2+k3)>R:
        fac=R/(4*(k2+k3))
        k2*=fac;k3*=fac
    k=(k2+k3,k2,k3)
    y,z=k2/L2,k3/L3
    G=mixed_gram(s,r)
    gk=[sum(k[j]*G[i][j] for j in range(3)) for i in range(3)]
    Q=sum(a*b for a,b in zip(k,gk))
    gR=1/R-delta+4*(1-delta)*Q/(R*R)
    g=[1/a-3*delta-8*(1-delta)*b/R for a,b in zip(k,gk)]
    tangent=(gR/delta,L2*(g[0]+g[1]),L3*(g[0]+g[2]),S*g[0])
    coords=(q,y,z,F(0)); lo=(0,0,0,-5); hi=(4,5,5,5)
    gap=sum(max(a*(l-u),a*(h-u)) for a,l,h,u in zip(tangent,lo,hi,coords))
    assert gap>=0
    root=(R-sum(k))/2
    weights=(root,root)+tuple(2*v for v in k for _ in range(2))
    return R*64*k[0]*k[1]*k[2],delta*(R+3*sum(k))+4*(1-delta)*Q/R,gap,weights

if __name__=="__main__":
    print("off tie",mixed_powers(F(1,4),F(3,4)),mixed_profile(1,0))
    print("on tie",mixed_powers(F(1,2),F(1,2)),mixed_profile(1,1))
