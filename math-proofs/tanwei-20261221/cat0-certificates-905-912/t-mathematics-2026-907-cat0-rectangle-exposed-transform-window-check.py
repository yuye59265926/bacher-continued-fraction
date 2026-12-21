"""Author cold replay; standard library; A429 and A430 alongside."""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from random import Random
from runpy import run_path

path=Path(__file__)
A=run_path(str(path.with_name("t-tool-2026-cat0-rectangle-affine-certificate.py")))
B=run_path(str(path.with_name("t-tool-2026-cat0-double-barycenter-certificate.py")))
shift,pad,rect,entry,check,coeff,radius,box,starbound=(A[k] for k in (
    "shift_distinct_pairs","padded_pairs","rectangle_sums","triple_invert",
    "rectangle_audit","affine_coefficients","window_radius","sqrt_box","product_padding_box"))
quad,audit,axes=(B[k] for k in ("quadratic","audit","product_stars"))


def law_tests():
    R=Random(430907)
    N=0
    for m in range(3,21):
        for _ in range(10):
            delta=[F(R.randrange(-5,6),40*m) for _ in range(m)]
            mid=sum(delta)/m
            w=[F(1,m)+t-mid for t in delta]
            a=[2*x-F(1,m) for x in w]
            if max(a)>F(1,2): # when m=3, use fixed admissible uneven measure
                w=[F(1,3)+F(1,48),F(1,3),F(1,3)-F(1,48)]
                a=[2*x-F(1,m) for x in w]
            for funcs,weights in ((shift,a),(pad,w)):
                P=funcs(weights)
                assert all(i!=j and x>=0 for (i,j),x in P.items())
                assert sum(P.values())==1
                for i,z in enumerate(weights):
                    assert sum(v for k,v in P.items() if i in k)==2*z
                if funcs==pad:
                    assert min(P.values())>=F(1,m*(m-1))
                N+=1
    assert shift([F(1,2),0,F(1,2)])[(0,2)]==1
    return N


def matrix_tests():
    R=Random(907430)
    N=C=0
    for _ in range(80):
        p,q=R.randrange(3,10),R.randrange(3,11)
        E=[[F(R.randrange(-20,20),R.randrange(1,9)) for j in range(q)]
           for i in range(p)]
        D=rect(E)
        for i,j in product(range(p),range(q)):
            a,b=R.sample([x for x in range(p) if x!=i],2)
            c,d=R.sample([y for y in range(q) if y!=j],2)
            assert entry(D,[i,a,b],[j,c,d])==E[i][j]
            N+=1
        L0=-min(F(0),min(D.values()))
        U=[[t+2 for t in row] for row in E]
        out=check(U,[F(1,p)]*p,[F(1,q)]*q,L0)
        assert out["bound"]>=out["actual"]>=0
        C+=1
    # 2 rows are a real null shape for the linear matrix map.
    E=[[1,-3,2],[-1,3,-2]]
    assert all(x==0 for x in rect(E).values())
    try:
        entry(rect(E),[0,1,0],[0,1,2])
        raise AssertionError("repeated row should fail")
    except ValueError:
        pass
    try:
        check([[F(199,100)]*3]*3,[F(1,3)]*3,[F(1,3)]*3,0)
        raise AssertionError("forged rectangle lower accepted")
    except ValueError:
        pass
    return N,C


def real_near_controls():
    # A_i at (a_i, epsilon * b_i), B_j at (center, b_j).
    # They are genuine points of the product of two real stars.
    N=0
    for m in range(6,21):
        p,q=m//2,m-m//2
        h=F(1,p)+F(1,q)
        M=4/h-4
        for den in (10**7,10**9,10**12,10**15):
            e=F(1,den)
            dd=1+e*e
            D=[[F(0)]*m for _ in range(m)]
            for i,j in combinations(range(m),2):
                if j<p:
                    value=4*dd
                elif i>=p:
                    value=4
                else:
                    value=1+(1+(-e if i==j-p else e))**2
                D[i][j]=D[j][i]=value/dd
            z=[F(1,p)]*p+[F(-1,q)]*q
            mu_nu=[1]*p+[1/dd]*q
            R=audit(D,z,mu_nu,mu_nu)
            T=m**3*(M*h-R["Q2"])
            assert 0<T<F(1,100)
            rows=[[D[i][j] for j in range(p,m)] for i in range(p)]
            # The true rectangle lower from the active same-side diameters.
            L0=4-4/dd
            C=check(rows,[F(1,p)]*p,[F(1,q)]*q,L0)
            assert C["actual"]<=120000*T
            assert max(abs(x-2) for row in rows for x in row)<=220000*m*m*T
            for g,g2,g4,H in ((lambda x:abs(x-2),0,2,2),
                              (lambda x:x*x,4,16,16)):
                G=[[g(x) if i!=j else 0 for j,x in enumerate(row)] for i,row in enumerate(D)]
                M0,k=coeff(m,g2,g4)
                assert M0==M
                residual=quad(G,z)-k*h
                assert abs(residual)<=245000*H*T
                for lam in (radius(m,H),-radius(m,H)):
                    assert R["Q2"]+lam*quad(G,z)<(M+lam*k)*h
            N+=1
    return N


def extremes():
    for m in range(6,41):
        p,q=m//2,m-m//2
        D,z,_,_=axes(p,q)
        for g,g2,g4 in ((lambda x:abs(x-2),0,2),(lambda x:x*x,4,16)):
            G=[[g(x) if i!=j else 0 for j,x in enumerate(row)] for i,row in enumerate(D)]
            M,k=coeff(m,g2,g4)
            h=sum(x*x for x in z)
            assert quad(D,z)==M*h and quad(G,z)==k*h
    P=starbound(3,4,F(99,100),1,10)
    S=starbound(3,4,1,1,10)
    assert P[0]>S[1]
    for u in (F(0),F(1),F(4,9),F(2),F(111,121)):
        a,b=box(u)
        assert 0<=a<=b and a*a<=u<=b*b
    return P[0]-S[1]


def main():
    ll=law_tests()
    n,rr=matrix_tests()
    k=real_near_controls()
    gap=extremes()
    print(ll,"endpoint laws;",n,"exact cell inversions and",rr,"matrix audits.")
    print(k,"true near-product CAT(0) tables; 35 exact extremal sizes.")
    print("m=7 true unequal-radius c=10 gain >",
          F(gap.numerator*10**6//gap.denominator,10**6),
          "; wrong rectangle and two-row null controls passed.")

if __name__=="__main__":
    main()
