"""A373: continuum gap constant and exact-checked finite caterpillar witnesses.
Inputs: n internal sites, nonadjacent released vertical-leaf indices.
Numeric tangent profile rounded to rational coordinates; verifier is exact.
Metric is 3/4 * dx^2 + dy^2. Standard library only.
"""
from fractions import Fraction as F
from math import pi,sqrt,tan,isqrt

def gaps(n,release):
    J=tuple(sorted(release))
    if n<3 or not J or J[0]<1 or J[-1]>n-2 or any(j-i<2 for i,j in zip(J,J[1:])):
        raise ValueError("nonadjacent internal vertical releases required")
    lengths=(F(J[0],n),)+tuple(F(j-i,n) for i,j in zip(J,J[1:]))+(F(n-J[-1],n),)
    return lengths,max((2*lengths[0],2*lengths[-1])+lengths[1:-1])

def limit(n,release):
    """Predicted n^2(s_max-1) from the given location fractions."""
    _,D=gaps(n,release)
    return 3*pi*pi/(4*float(D)**2)

def witness(n,release,kappa,digits=13):
    """s=1+kappa/(2n^2); success only if all finite rational edge inequalities verify."""
    J=tuple(sorted(release))
    lengths,D=gaps(n,J)
    kappa=F(kappa)
    if kappa<=0 or float(kappa)>=2*limit(n,J):
        raise ValueError("kappa must be positive and below the profile limit")
    s=1+kappa/(2*n*n)
    eta=1-1/s**2
    q=float(kappa)+.2*(2*limit(n,J)-float(kappa))
    h=sqrt(3)/2
    w=sqrt(q/2)/h
    den=10**digits
    jump=set(J)
    X=[F(0)]*n
    for i in range(n):
        if i in jump:
            continue
        if i<J[0]:
            phase=(i+1)/n
        elif i>J[-1]:
            phase=(i-n)/n
        else:
            lo=max(j for j in J if j<i)
            hi=min(j for j in J if j>i)
            phase=(i-(lo+hi)/2)/n
        x=-sqrt(2*q)*tan(w*phase)/(h*n)
        X[i]=F(round(x*den),den)
    Y=[F(0)]*n
    for i in range(n):
        sg=1 if i%2 else -1
        if i in jump:
            continue
        else:
            m=1-eta-F(3,4)*X[i]**2
            if m<=0:
                raise ArithmeticError("vertical section exceeded radius")
            p=isqrt((m.numerator*den*den)//m.denominator)
            Y[i]=sg*(1-F(p,den))
    for i in J:
        X[i]=(X[i-1]+X[i+1])/2
        Y[i]=F(-1 if i%2 else 1,2)+(Y[i-1]+Y[i+1])/2
    Q=[(F(i),F(i%2,2)) for i in range(n)]
    L=[(F(-1),F(1,2)),(F(n),F(n%2,2))]+[(x,y+(1 if i%2 else -1)) for i,(x,y) in enumerate(Q)]
    V=[(x+dx,y+dy) for (x,y),dx,dy in zip(Q,X,Y)]
    for i in J:
        x,y=V[i]
        L[i+2]=x,y+F(1 if i%2 else -1,2)
    V=tuple((s*x,s*y) for x,y in V+L)
    E=[(n,0)]+[(i,i+1) for i in range(n-1)]+[(n-1,n+1)]+[(i,n+2+i) for i in range(n)]
    def length(i,j):
        return F(3,4)*(V[i][0]-V[j][0])**2+(V[i][1]-V[j][1])**2
    maxlen=max(length(i,j) for i,j in E)
    if maxlen>=1:
        raise ArithmeticError("trial did not pass exact unit-length test; increase n or lower kappa")
    return dict(points=V,edges=tuple(E),released=tuple(n+2+i for i in J),
                expansion=s,max_squared=maxlen,D=D)

if __name__=="__main__":
    for j,k in ((100,5),(200,12)):
        print("N=400 released",j,"limit",limit(400,[j]))
        try:
            y=witness(400,[j],k)
            print("kappa",k,"exact margin",float(1-y["max_squared"]))
        except ArithmeticError as e:
            print(e)
