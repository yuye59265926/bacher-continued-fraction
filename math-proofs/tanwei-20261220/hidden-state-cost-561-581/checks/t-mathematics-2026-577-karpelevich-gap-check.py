"""Author replay for #577. Run beside karpelevich_gap.py."""
from fractions import Fraction as F
from itertools import product
from karpelevich_gap import (cmul,cinv,cadd,cscale,eigen_witness,reserve,compile_gap,
                             periodic_lower)


def gap_value(n,z,R,U,A,B,K):
    v=F(1),F(0)
    for _ in range(n):
        v=cmul(v,z)
    return R**n*(A+cmul(B,v)[0])+K*U**n


def as_words(w,pi,P,labels):
    if not w:
        return F(1)
    v=[p if b==w[0] else F(0) for p,b in zip(pi,labels)]
    for a in w[1:]:
        v=[sum(x*P[i][j] for i,x in enumerate(v)) if b==a else F(0)
           for j,b in enumerate(labels)]
    return sum(v)


def pow_complex(z,k):
    u=(F(1),F(0))
    for _ in range(k):
        u=cmul(u,z)
    return u


def zero_run(n,z,R,U,A,B,K,pi0):
    if n==0:
        return F(1)
    m=n-1
    geom=R**m/(1-R)**2
    c0=(R*z[0],R*z[1])
    inv=cinv((1-c0[0],-c0[1]))
    osc=cmul(cmul(B,pow_complex(c0,m)),cmul(inv,inv))[0]
    tail=K*U**m/(1-U)**2
    return pi0*(A*geom+osc+tail)


def test_case(P,pi,z,v,R,U,A,B,K):
    P0=compile_gap(P,pi,z,v,R,U,A,B,K)
    p,T,labs=P0
    assert min(p)>0 and sum(p)==1
    assert len(p)==len(P)+1+int(K!=0)
    assert all(min(row)>=0 and sum(row)==1 for row in T)
    assert all(sum(p[i]*T[i][j] for i in range(len(p)))==p[j] for j in range(len(p)))
    g0=T[0][0]
    assert 0<=g0<1
    beta=list(T[0][1:])
    for n in range(1,31):
        assert sum(y*T[i+1][0] for i,y in enumerate(beta))==gap_value(n-1,z,R,U,A,B,K)
        beta=[sum(y*T[i+1][j+1] for i,y in enumerate(beta)) for j in range(len(beta))]
    W=[zero_run(n,z,R,U,A,B,K,p[0]) for n in range(8)]
    count=0
    for n in range(7):
        for w in product((0,1),repeat=n):
            ends=[i for i,a in enumerate(w) if a]
            if not ends:
                q=W[n]
            else:
                a,b=ends[0],n-1-ends[-1]
                q=(W[a]-W[a+1])*(W[b]-W[b+1])/p[0]
                for i,j in zip(ends,ends[1:]):
                    d=j-i-1
                    q*=(W[d]-2*W[d+1]+W[d+2])/p[0]
            assert q==as_words(w,p,T,labs)
            count+=1
    return count


def main():
    pi=[F(1,4)]*4
    base=[[F((j-i)%4==1) for j in range(4)] for i in range(4)]
    v=[(F(2),F(3)),(F(-3),F(2)),(F(-2),F(-3)),(F(3),F(-2))]
    c=0
    for rho in (F(1),F(3,4),F(1,2)):
        P=[[rho*m+(1-rho)*p for m,p in zip(row,pi)] for row in base]
        z=F(0),rho
        norms=[q[0]**2+q[1]**2 for q in eigen_witness(P,pi,z,v)[3]]
        assert max(norms)==1
        for K in (F(-1,12),F(0),F(1,12)):
            c+=test_case(P,pi,z,v,F(1,4),F(1,8),F(1,3),(F(1,12),F(1,24)),K)
    print(c,"stationary word identities; 270 direct gap identities; negative, zero and positive auxiliary")
    A=F(25,8)*(1-F(1,64))**2
    C=F(729,289)*(1-F(9,640))**2
    bound=F(225,544)*(1+F(6,320)+F(1,4096))
    assert A-C-bound==F(146407923,946995200)>F(1,8)
    assert reserve(A,(bound,0),-C)
    for q in range(3,21):
        assert periodic_lower(q,1)==q+2
        assert periodic_lower(q,1,True)==q+2
        assert periodic_lower(q,q)==2*q
        assert periodic_lower(q,q,True)==2*q+1
    for T,err in [
        ((F(1,12),(F(1,12),F(1,24)),-F(1,12)),"strict"),
        ((F(1,3),(F(1,12),F(1,24)),-F(1,12)),"normalization")]:
        try:
            compile_gap(base,pi,(0,1),v,F(1,4),F(1,8),*T,
                        g0=F(0) if err=="normalization" else None)
        except ValueError as ex:
            assert err in str(ex)
        else:
            raise AssertionError("invalid input unexpectedly accepted")
    print("strict base reserve, periodic lower and invalid-certificate controls")


if __name__=="__main__":
    main()
