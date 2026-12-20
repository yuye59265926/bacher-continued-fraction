"""A137: convex-boundary chord certificates and localized angular budgets.

Rational computations. Geometry constants are caller-certified; a finite
chord sample is not by itself a continuous transport or quadrature proof.
"""
from fractions import Fraction as F


def convex_boundary_constant(d,c,C,L,rho,kappa_lower):
    """Upper comparison factor W1 / mean hyperplane W1 on boundary.

    Normalize body diameter to 1 before supplying all geometry constants:
    c h^2 <= nu_x dot (x-y) <= C h^2,
    ||nu_x-nu_y|| <= L||x-y||, and normalized surface mass of every
    open boundary rho-ball <= 1/4. kappa_lower bounds 2 area(boundary) /
    area(unit direction sphere) from below. W1 ratio is scale invariant.
    """
    c,C,L,rho,kap=map(F,(c,C,L,rho,kappa_lower))
    if not isinstance(d,int) or d<2 or not (0<c<=C and L>=0 and 0<rho<1 and kap>0):
        raise ValueError("invalid dimension or geometric bounds")
    M=C/c
    amin=3*rho*rho/(4*M)
    gap=rho*rho/(48*M*M)
    lip_a=4*M+(1+M)*(L+C)/c
    sup_g=(1+1/gap)/amin
    lip_g=(1+2/gap)/amin+(1+1/gap)*lip_a/(amin*amin)
    fold=2*(d+1)/(c*c)+L/(c*c*c)
    return 2*(fold*sup_g+lip_g/(c*c))/kap


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def _prepare(points,weights,ratios):
    P=[tuple(map(F,p)) for p in points]
    n=len(P)
    if n<2 or len(set(P))!=n or not P[0] or any(len(p)!=len(P[0]) for p in P):
        raise ValueError("at least two distinct points in matching coordinates required")
    w=list(map(F,weights))
    R=[list(map(F,r)) for r in ratios]
    if len(w)!=n or min(w)<=0 or len(R)!=n or any(len(r)!=n for r in R):
        raise ValueError("positive weights and a square ratio table required")
    w=[a/sum(w) for a in w]
    if any(R[i][j]<=0 or R[i][j]*R[j][i]!=1 for i in range(n) for j in range(n)):
        raise ValueError("ratio table must be positive reciprocal")
    A=[sum(w[j]*sum((x-y)**2 for x,y in zip(P[i],P[j]))*R[i][j]
           for j in range(n)) for i in range(n)]
    return P,w,A


def _solve(A,b):
    n=len(A)
    T=[list(a)+[x] for a,x in zip(A,b)]
    for j in range(n):
        k=next((i for i in range(j,n) if T[i][j]),None)
        if k is None:
            raise ValueError("singular finite chord correction")
        T[j],T[k]=T[k],T[j]
        x=T[j][j]
        T[j]=[a/x for a in T[j]]
        for i in range(n):
            if i!=j and T[i][j]:
                y=T[i][j]
                T[i]=[t-y*s for t,s in zip(T[i],T[j])]
    return tuple(a[-1] for a in T)


def finite_chord_solve(points,weights,ratios,values):
    """Solve (A I + K)g=f on the listed points via d+2 unknowns.

    K_ij=||x_i-x_j||^2 times normalized weight w_j.
    A_i=sum_j K_ij ratios[i][j]. For >=3 distinct points and positive
    reciprocal ratios the finite operator is invertible; two may fail.
    """
    P,w,A=_prepare(points,weights,ratios)
    f=list(map(F,values))
    if len(f)!=len(P):
        raise ValueError("one value per point required")
    d=len(P[0])
    V=[(F(1),)+p+(dot(p,p),) for p in P]
    VM=[(v[-1],)+tuple(-2*x for x in v[1:-1])+(v[0],) for v in V]
    cols=d+2
    M=[[F(i==j)+sum(u*v[i]*vm[j]/a for u,v,vm,a in zip(w,V,VM,A))
        for j in range(cols)] for i in range(cols)]
    b=[sum(u*v[i]*z/a for u,v,z,a in zip(w,V,f,A)) for i in range(cols)]
    z=_solve(M,b)
    return tuple((v-dot(vm,z))/a for v,vm,a in zip(f,VM,A))


def mean_gate_bound(codimension, decay_order, cap_constant, frequency):
    """Bound E min(1,(frequency*q)^(-decay_order)) given P(q<=t)<=C t^s.

    q in [0,1], 0<t<=1, C=cap_constant, s=codimension. Frequency >=1.
    Applies to a Haar k-plane with q the transverse size of a fixed unit vector
    once its Beta cap constant has been certified.
    """
    s,N=codimension,decay_order
    c,m=F(cap_constant),F(frequency)
    if not isinstance(s,int) or not isinstance(N,int) or not (0<s<N and c>=1 and m>=1):
        raise ValueError("need 0<s<N, C>=1, and frequency>=1")
    factor=1+F(2**s,1)/(1-F(1,2**(N-s)))
    return min(F(1),c*factor/m**s)
