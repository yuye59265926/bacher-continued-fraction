"""Author exact rational tests for #538. Put A61 beside this file as
inner_taylor_graph.py. Tests the adapter, exact differentiated KKT, and
algebraic brackets for inner proxy fits. Not an independent proof.
"""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from io import StringIO
from itertools import product
import json
import sys

from inner_taylor_graph import inner_majorant, jet, main, minimum_order, transfer_exponents


def base(y,p,M):
    r=y**M/(1-y)
    dr=M*y**(M-1)/(1-y)+y**M/(1-y)**2
    ddr=M*(M-1)*y**(M-2)/(1-y)+2*M*y**(M-1)/(1-y)**2+2*y**M/(1-y)**3
    return y**p+r,p*y**(p-1)+dr,p*(p-1)*y**(p-2)+ddr


def exact_time(y,vals,sigma):
    h,g,H=vals
    D=1-y-h*g
    N=(h+sigma)*g
    assert D>0
    t=N/D
    derivative=((g*g+(h+sigma)*H)*D+N*(1+g*g+h*H))/D**2
    if y>0:
        lam=h+sigma+t*h
        assert lam>0 and t>0
        assert lam*g+t*(y-1)==0
        tangent_hessian=(1+t)*g*g+t+lam*H
        assert tangent_hessian>0 and D/tangent_hessian==1/derivative
    return t,derivative


def sample_paths():
    jets=velocities=brackets=0
    for p,sigma in product((2,4,6),(0,1)):
        a=Q(1,p-1 if sigma else 2*p-1)
        M=minimum_order(a)
        beta,c,I=transfer_exponents(M,a)
        assert M%2==0 and (M-2)*a>=3 and (M-4)*a<3
        assert beta>=1+a and c>=a-1 and I>=a
        A,poly=inner_majorant(1,M,[((p,),1)],2,2*M*M)
        assert A==2*M
        def prox(y):
            v,g,H=jet(poly,(y,))
            return v,g[0],H[0][0]
        for n in range(-16,17):
            y=Q(n,64)
            H=base(y,p,M)
            T=(y**p,p*y**(p-1),p*(p-1)*y**(p-2))
            B=prox(y)
            assert abs(H[0]-T[0])<=2*abs(y)**M
            assert abs(H[2]-T[2])<=2*M*M*abs(y)**(M-2)
            assert H[0]<=B[0] and H[2]>=0 and B[2]>=0
            jets+=1
        for i in range(4,11):
            y=Q(1,2**i)
            t,_=exact_time(y,base(y,p,M),sigma)
            lo,hi=y/2,y
            assert exact_time(lo,prox(lo),sigma)[0]<=t<=exact_time(hi,prox(hi),sigma)[0]
            velocities+=3
            for _ in range(48):
                mid=(lo+hi)/2
                tm,dt=exact_time(mid,prox(mid),sigma)
                velocities+=1
                assert dt>0
                if tm<t:
                    lo=mid
                else:
                    hi=mid
            assert exact_time(lo,prox(lo),sigma)[0]<=t<=exact_time(hi,prox(hi),sigma)[0]
            velocities+=2
            assert hi-lo<=y/2**49
            assert abs(prox(hi)[0]-base(y,p,M)[0])<y**p
            brackets+=1
    return jets,velocities,brackets


def transverse():
    count=0
    for sigma,k in product((0,1),range(5,35)):
        u=Q(1,2**k); x=u*u
        den=1-u-2*u*(x+sigma)
        t=u/den
        lam=t*(x+sigma)
        assert lam>0
        assert u+t*(u-1)+2*u*lam==0
        tprime=(den+u*(1+6*u*u+2*sigma))/den**2
        # Yields the same derivative via the scaled multiplier KKT system.
        assert 1/tprime==den/(1+t+4*t*u*u+2*lam)
        assert 0<1/tprime<=1 and u<=t<=2*u
        count+=1
    return count


def radial_and_cli():
    tests=0
    for d,M in product((2,3,4),(4,6,8,10)):
        A,poly=inner_majorant(d,M,[],Q(1,3),M)
        assert A==1
        for k in range(1,11):
            x=tuple(Q((-1)**j*(k+j),k*j+4) for j in range(d))
            r=sum(v*v for v in x);q=M//2
            h,g,H=jet(poly,x)
            assert h==r**q
            for i in range(d):
                assert g[i]==M*r**(q-1)*x[i]
                for j in range(d):
                    assert H[i][j]==M*(i==j)*r**(q-1)+M*(M-2)*x[i]*x[j]*r**(q-2)
            tests+=1
    argv=sys.argv
    try:
        for args,target in [
            (["order","1/7"], {"order":24,"exponents":["17/14","-11/14","3/14"]}),
            (["majorant","2","4","[[[2,0],1]]","1","2"],
             {"bump":"1","terms":[[[0,4],"1"],[[2,0],"1"],[[2,2],"2"],[[4,0],"1"]]}),
        ]:
            sys.argv=["inner_taylor_graph.py",*args]
            buf=StringIO()
            with redirect_stdout(buf):
                main()
            assert json.loads(buf.getvalue())==target
    finally:
        sys.argv=argv
    return tests,2


if __name__=="__main__":
    print("%d inner/convex graph jets; %d exact differentiated KKT checks; %d same-parameter algebraic brackets"%sample_paths())
    print(f"{transverse()} transverse-fibre checks (including weak activity)")
    print("%d radial polynomial jets; %d independent CLI modes"%radial_and_cli())
