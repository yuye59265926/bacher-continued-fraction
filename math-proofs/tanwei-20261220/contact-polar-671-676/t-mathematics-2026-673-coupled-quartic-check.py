"""Frozen #673 author replay; standard library + A196."""
from fractions import Fraction as Q
from itertools import permutations,product
from math import factorial
from coupled_quartic_kernel import (quartic_hessian as HH, convexity_certificate as valid,
                              quartic_mass_weights as coeff, radial_true_integrals as radial)
def det_cols(*cols):
    n=len(cols)
    value=Q(0)
    for p in permutations(range(n)):
        sign=(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        fac=sign
        for i in range(n):
            fac*=cols[i][p[i]]
        value+=fac
    return value
def app(M,v):
    return tuple(sum(a*b for a,b in zip(row,v)) for row in M)
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def d2(A,B):
    return (A[0][0]*B[1][1]+A[1][1]*B[0][0]-2*A[0][1]*B[0][1])/2
W=((Q(0),Q(1,6)),(Q(1,2),Q(4,6)),(Q(1),Q(1,6)))
cases=0
for a,g,k,zsign in product(map(Q,("0","2","4","6")),map(Q,("1/3","1")),map(Q,("0","1")),(1,-1)):
    x,z1,z2=Q(1,3),Q(2,5),Q(zsign,7)
    G=(2*x,4*z1**3+2*a*z1*z2*z2,4*z2**3+2*a*z2*z1*z1)
    v1=(-G[1],G[0],Q(0))
    v2=(-G[2],Q(0),G[0])
    u,v,w=HH(a,z1,z2)
    F=((2,0,0),(0,u,v),(0,v,w))
    H=((Q(1,4),0,0),(0,g,g/3),(0,g/3,g/9))
    N=(1,)+G
    Rho,Jump=Q(1,2),Q(1)
    A=tuple(tuple(dot(i,app(F,j)) for j in (v1,v2)) for i in (v1,v2))
    B=tuple(tuple(dot(i,app(H,j)) for j in (v1,v2)) for i in (v1,v2))
    def ordinary(l):
        alpha,beta,gamma=sum(l[:4]),l[4],l[5]
        edgeN=tuple(alpha*p for p in N)
        edge0=(beta,0,0,0)
        P=sum(l)
        def at(r,t):
            cols=[(0,)+tuple(alpha*r*y+gamma*z for y,z in zip(app(F,v0),app(H,v0)))
                  for v0 in (v1,v2)]
            J=abs(det_cols(edgeN,edge0,*cols))
            p0=alpha*r+beta*t
            return J*(P-k*p0)*(P+k*p0)
        return Rho*Jump*sum(cr*ct*at(Rho*r,Jump*t) for r,cr in W for t,ct in W)
    change=sum((-1)**(6-sum(l))*ordinary(l) for l in product((0,1),repeat=6))/factorial(6)
    cp,cm=coeff(Jump,Rho,k)
    # Before divergence, the pure det coefficient is cp/3.
    # det_T * |grad| * area(v1,v2) = det of v-coordinate form divided by G_0.
    expected=((cp/3)*d2(A,A)/(G[0]**2)+cm*d2(A,B)/(G[0]**2))*G[0]
    assert change==expected>=0
    cases+=1

for a in map(Q,("-1","0","1","2","6","7")):
    v=valid(a)
    if not v["convex"]:
        H=v["H"]
        assert min(H[0],H[2],H[0]*H[2]-H[1]**2)<0
    else:
        for x,y in product(map(Q,("-2/3","0","1/7")),repeat=2):
            h=Q(2,5)
            un=HH(a,x,y)
            at=HH(a,h*x,h*y)
            assert at==tuple(h*h*z for z in un)
            assert un[0]*un[2]-un[1]**2>=v["det_lower_multiplier"]*x*x*y*y
            if a==6:
                assert x**4+6*x*x*y*y+y**4==((x+y)**4+(x-y)**4)/2

# Independent radial angular averages and one-dimensional sine integrals.
# Q(r) powers after q=|z|^2; 2*sqrt(h-q^2) is the *joint* x-width.
I2=(Q(1,16),2,1) # integral q^2 sqrt(1-q^2)dq times pi
I1=Q(1,3)
rad=radial(1,1,1)
assert rad["pure"][0]==2*2*48*I2[0]==12
assert rad["axial"][0]==2*48*I2[0]==6
assert rad["null"][0]==2*2*Q(12+4,2)*I1==Q(32,3)
# H_z1z1=z1^2: use exact angular means cos^2=1/2, cos^2 sin^2=1/8.
assert rad["growing"][0]==2*2*(4*Q(1,2)+8*Q(1,8))*I2[0]==Q(3,4)
assert coeff(1,Q(1,2),1)[0]*rad["pure"][0]==Q(1,10)
assert coeff(1,Q(1,2),1)[1]*rad["null"][0]==Q(7,90)
print(f"#673: {cases} independent true 4D Jacobian/six-color tests; sharp convex "
      "quartic, anisotropic scaling, and exact radial angular controls: OK")
