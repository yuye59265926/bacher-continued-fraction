#!/usr/bin/env python3
"""Author replay #488. Exact identities/accepted-rejected certs + quadrature controls."""
from copy import deepcopy
from fractions import Fraction as F
from math import atan2, comb, cos, pi, sin, sqrt
from arcsine_energy_certificate import moment, taylor_tangent, triangle_example, verify


def w2_atomic_uniform(x,p,m):
    return m*m/3 + sum(w*a*a for a,w in zip(x,p))-m*sum(
        a*(sum(p[:i+1])**2-sum(p[:i])**2) for i,a in enumerate(x))


def cdf_norm(x,p,m):
    t=0
    ans=F(0)
    for i,left in enumerate((0,)+tuple(x)):
        right=(tuple(x)+(m,))[i]
        ans += t*t*(right-left)-t*(right*right-left*left)/m+(right**3-left**3)/(3*m*m)
        if i<len(p):t+=p[i]
    return m*ans


def exact_checks():
    count=0
    for m in (F(1),F(3,5),F(11,7)):
        for i in range(9):
            for j in range(i,9):
                for w in (F(0),F(1,5),F(1,2),F(4,7),F(1)):
                    x=(m*i/8,m*j/8)
                    p=(w,1-w)
                    assert w2_atomic_uniform(x,p,m)==cdf_norm(x,p,m)>=0
                    count+=1
    for k in range(1,18):
        ck=F(2**(k+1),k*k*comb(2*k,k))
        cl=F(2**(k+2),(k+1)**2*comb(2*k+2,k+1))
        assert cl/ck==F(k*k,(k+1)*(2*k+1))
        assert moment(2*k)/moment(2*k-2)==F(2*k-1,2*k)
        count+=2
    triangle=triangle_example()
    result=verify(triangle)
    a,b=taylor_tangent(12,F(1,2))
    assert F(result["lower_bound"])==3*(a+b/2)/16
    assert 0<pi*pi/48-float(F(result["lower_bound"]))<4e-10
    bad=deepcopy(triangle)
    bad["sos"]["squares"][0][1][-1]=-1
    try: verify(bad)
    except ValueError: pass
    else: raise AssertionError("wrong square certified")
    grid=deepcopy(triangle)
    del grid["sos"]
    grid["grid"]=24
    grid_result=F(verify(grid)["lower_bound"])
    assert grid_result < F(result["lower_bound"])
    assert grid_result>0
    assert verify({"n":1,"order":1,"segments":[],"potentials":[[]],"grid":1})["lower_bound"]=="0"
    print(f"exact scalar identities: {count}; three valid and one rejected certificate; triangle lower={float(F(result['lower_bound'])):.12f}; grid={float(grid_result):.12f}")


def angle_w2_uniform(a):
    a.sort()
    n=len(a); m=pi/2
    return m*m/(12*n*n)+sum((v-m*(i+.5)/n)**2 for i,v in enumerate(a))/n


def numeric():
    N=900; M=180
    # Conjugate a shear by a different shear. All 3 maps preserve Haar.
    # theta -> theta-sin(u); u -> u+h*sin(theta-sin(u));
    # theta -> theta+sin(updated_u). This is not merely a fixed
    # random independent phase rotation across time.
    pts=[]
    for i in range(N):
        for j in range(M):
            theta=(i+(j+.5)/M)*2*pi/N
            A=cos(theta)
            root=sqrt(1+A)
            u=(j+.5)*2*pi/M
            s=sin(u)
            phi=theta-s
            q=sin(phi)
            speed=-sin(theta)*cos(u)*q
            pts.append((A,root,phi,u,q,speed))
    kinetic=sum(v[-1]**2 for v in pts)/len(pts)/8
    angles=[]
    for h in (.16,.10,.065,.04):
        phi=[]
        radial=0
        for A,root,P,u,q,speed in pts:
            B=cos(P+sin(u+h*q))
            phi.append(atan2(sqrt(1-B),root))
            radial+=(sqrt(2+A-B)-sqrt(2))**2
        ra=radial/len(pts)/h**2
        an=angle_w2_uniform(phi)/h**2
        angles.append(an)
        assert abs(ra-kinetic)<.005*kinetic
        print(f"common-marginal shear h={h:.3f}: radial/h^2={ra:.9f}, angular/h^2={an:.9f}, predicted={kinetic:.9f}")
    assert max(angles)<.005*kinetic
    h=.04
    theta=[(i+.5)*pi/N for i in range(N)]
    phi=[]
    for t in theta:
        A=cos(t); B=A+h*(1-A*A)
        phi.append(atan2(sqrt(1-B),sqrt(1+A)))
    drift=(sum(phi)/N-pi/4)/h
    assert abs(drift+1/(2*pi))<.005
    assert angle_w2_uniform(phi)/h**2>=drift*drift
    print(f"nonstationary control h={h:.3f}: angular mean drift/h={drift:.9f}, predicted={-1/(2*pi):.9f}")


if __name__=="__main__":
    exact_checks()
    numeric()
