"""A309: single Fourier-ring sparse angular probe plans for convex supports.

planning functions use exact integer arithmetic. quadrature and compensation
are floating diagnostics, not a certified inverse or a certified radius.
Run this file for a short planning example. Standard library only.
"""
from cmath import exp
from math import cos, sin, pi, factorial, hypot, isfinite

TAU=2*pi


def supports(even,odd):
    """Return sorted unsigned mode tuples. Positive modes mean both phases."""
    e=tuple(sorted(set(even)))
    o=tuple(sorted(set(odd)))
    if any(type(k) is not int or k<0 or k%2 for k in e):
        raise ValueError("even modes must be nonnegative even integers")
    if not o or any(type(k) is not int or k<3 or not k%2 for k in o):
        raise ValueError("a nonempty set of odd modes >=3 is required")
    return e,o


def signed(u):
    return set(u)|{-i for i in u}


def probe_plan(even,odd):
    """A sufficient isolated-frequency plan; not a universal/minimal test.

    Output residues are for theta_j=pi*j/count and frequency n=2*k.
    Collision means this theorem does not apply, not exact nonidentifiability.
    """
    e,o=supports(even,odd)
    e2={i//2 for i in signed(e)}
    pairs={(i+j)//2 for i in o for j in o}
    t=signed(pairs)
    so=signed(o)
    p={(i+j)//2 for i in so for j in so}
    conflict=e2&t
    if conflict:
        return {"count":None,"conflicts":tuple(sorted(2*i for i in conflict if i>0)),
                "hiding_order":hiding_order(e,o)}
    N=max(e+o)
    def good(q):
        residues={k%q for k in e2}
        freq={k%q:0 for k in t}
        for k in p:
            u=k%q
            if u in freq:
                freq[u]+=1
        return (len(residues)==len(e2) and len(freq)==len(t) and
                residues.isdisjoint(freq) and all(n==1 for n in freq.values()))
    q=next(q for q in range(1,2*N+2) if good(q))
    return {"count":q,"conflicts":(),"even_k":tuple(sorted(e2)),
            "witness_k":tuple(sorted(t)),"odd_product_k":tuple(sorted(p)),
            "generic_count":2*N+1,"hiding_order":hiding_order(e,o)}


def hiding_order(even,odd):
    """{m:2(j+1)} if 2m,...,2jm are allowed, using rotated pairs.
    The same obstruction compares to the disk when 0 is also allowed.
    """
    e,o=supports(even,odd)
    es=set(e)
    out={}
    for m in o:
        j=1
        while 2*m*j in es:
            j+=1
        out[m]=2*j
    return out


def angular_grid(count):
    if type(count) is not int or count<1:
        raise ValueError("positive integer count")
    return tuple(pi*j/count for j in range(count))


def dft(samples,k):
    q=len(samples)
    return sum(v*exp(-2j*pi*k*j/q) for j,v in enumerate(samples))/q


def bessel(order,x):
    term=(x/2)**order/factorial(order)
    y=term
    for k in range(1,100):
        term*=-x*x/(4*k*(k+order))
        y+=term
        if abs(term)<=max(abs(y),1e-200)*1e-17:
            break
    return y


def pair_top_multiplier(n,m,r):
    """Coefficient from exp(i*n*theta), exp(i*m*theta) (bilinear Q).
    
    Uses normalized Fourier / (2*pi). A diagnostic, not a rigorous
    nonvanishing test outside the analytic guarantee 0<r<=1.
    """
    supports((),(n,m))
    if not 0<r<=4:
        raise ValueError("numeric Bessel range: 0<r<=4")
    k=n+m
    a=bessel(1,r)/r
    return (-1)**(k//2)*(-bessel(n,r)*bessel(m,r)
                         +a*((n+1)*(m+1)*bessel(k,r)-r*bessel(k+1,r)))


def dark_root():
    lo,hi=3.8,3.9
    for j in range(54):
        x=(lo+hi)/2
        if bessel(1,x)>0:
            lo=x
        else:
            hi=x
    return (lo+hi)/2


def directional_data(c,s,r,angles,*,nquad=256,differentiate=()):
    """Quadrature of actual normalized intensity of h=1+sum(c cos+s sin).

    Let normalized Fourier be integral/(2*pi). Optional Jacobian columns
    differentiate with respect to cosine coefficients listed in differentiate.
    A simple sufficient exact-geometry test for strict convexity is applied
    before numerical integration; it may reject valid larger supports.
    """
    if not 0<r<=4 or nquad<16 or any(not isfinite(v) for v in (*c.values(),*s.values())) or s.get(0,0):
        raise ValueError("require 0<r<=4, finite coefficients, and no sin(0)")
    modes=set(c)|set(s)
    if any(type(k) is not int or k<0 for k in modes):
        raise ValueError("modes are nonnegative integers")
    if sum(abs(1-k*k)*hypot(c.get(k,0),s.get(k,0)) for k in modes)>=1:
        raise ValueError("outside simple sufficient strict-convexity window")
    if sum(hypot(c.get(k,0),s.get(k,0)) for k in modes)>=1:
        raise ValueError("outside simple sufficient positive-support window")
    dg=tuple(differentiate)
    geom=[]
    for j in range(nquad):
        t=TAU*j/nquad
        f=fp=fc=0.
        for k in modes:
            C,S=cos(k*t),sin(k*t)
            a,b=c.get(k,0),s.get(k,0)
            v=a*C+b*S
            f+=v
            fp+=k*(-a*S+b*C)
            fc+=(1-k*k)*v
        geom.append((cos(t),sin(t),1+f,fp,1+fc,
                     tuple((cos(k*t),-k*sin(k*t),(1-k*k)*cos(k*t)) for k in dg)))
    y=[];jac=[]
    for a in angles:
        u,v=cos(a),sin(a)
        Z=0j;D=[0j]*len(dg)
        for x,w,h,hp,curv,base in geom:
            C,S=u*x+v*w,-u*w+v*x
            phase=C*exp(-1j*r*(C*h+S*hp))
            Z+=phase*curv
            for j,(p,pp,pc) in enumerate(base):
                D[j]+=phase*(pc-1j*r*(C*p+S*pp)*curv)
        Z*=1j/(r*nquad)
        y.append(abs(Z)**2)
        jac.append(tuple(2*(Z.conjugate()*z*1j/(r*nquad)).real for z in D))
    return tuple(y),tuple(jac)


def _linear(A,b):
    B=[list(row)+[y] for row,y in zip(A,b)]
    for i in range(len(B)):
        p=max(range(i,len(B)),key=lambda j:abs(B[j][i]))
        B[i],B[p]=B[p],B[i]
        u=B[i][i]
        if abs(u)<1e-19:
            raise ValueError("numerical Jacobian singular")
        B[i]=[x/u for x in B[i]]
        for j in range(len(B)):
            if j!=i:
                x=B[j][i]
                B[j]=[p-x*q for p,q in zip(B[j],B[i])]
    return [x[-1] for x in B]


def cosine_compensation(m,t,highest,r,*,ngrid=41,nquad=256,tol=2e-17):
    """Diagnostic: match projected even data to the disk with odd t*cos(m).

    Carrier set {0,2m,...,2m*highest}. Returns cosine coefficients, angles
    and residual curve. Reflection symmetry eliminates sine after projection.
    Higher terms can alias numerically; use enough grid points to cross-check.
    """
    supports((0,),(m,))
    if highest<0 or ngrid<=2*m*highest:
        raise ValueError("increase the grid to resolve compensated modes")
    ks=tuple(2*m*j for j in range(highest+1))
    ang=angular_grid(ngrid)
    disk,_=directional_data({}, {},r,ang,nquad=nquad)
    c={m:t,**{k:0. for k in ks}}
    basis=[[cos(k*a)/ngrid for a in ang] for k in ks]
    for _ in range(15):
        y,J=directional_data(c,{},r,ang,nquad=nquad,differentiate=ks)
        res=[v-x for v,x in zip(y,disk)]
        b=[sum(z*v for z,v in zip(row,res)) for row in basis]
        if max(map(abs,b))<=tol:
            return c,ang,tuple(res)
        A=[[sum(z*J[i][k] for i,z in enumerate(row)) for k in range(len(ks))]
           for row in basis]
        for k,v in zip(ks,_linear(A,b)):
            c[k]-=v
    raise ValueError("quadrature compensation did not converge at requested tolerance")


if __name__=="__main__":
    print(probe_plan((0,2,4,8,24),(3,7,13)))
    print(probe_plan((0,2,4,6,8,10,12),(3,5,7,9,11)))
