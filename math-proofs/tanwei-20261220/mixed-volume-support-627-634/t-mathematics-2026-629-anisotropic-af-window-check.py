"""Author exact rational replay for #629/A152."""
from fractions import Fraction as F
from itertools import product
from math import comb
from random import Random
from anisotropic_af_window import (plane_normal_multipliers, signed_sector,
    normalized_af_budget, product_window, cp2_tilted_countercontrol)

def test_plane():
    tests=0
    for D in range(2,12):
        for r in range(2,D+1):
            for field in ("R","C"):
                vals=plane_normal_multipliers(D,r,field,12)
                b=F(1,2) if field=="R" else F(1);a=b*(D-1);ar=b*(r-1)
                assert vals[1]==F(D-r,r*(D-1))
                for n,w in enumerate(vals):
                    poly=moment=J=F(1)
                    for j in range(n):
                        poly*=F(j-n)*(n+a+b-1+j)/((a+j)*(j+1))
                        moment*=(ar+j)/(ar+b+j)
                        J+=poly*moment
                    assert J==w
                    if n:assert 0<=w<=vals[n-1]
                    tests+=1
    return tests

def test_cp2_bands():
    rng=Random(629);N=0
    for e in (F(0),F(1,10),F(1,3),F(2,3),F(79,100)):
        lo,hi=1-e,1+2*e
        W=signed_sector(3,3,"C",1,lo,hi)
        assert W["R"]==F(1,14) and W["lower"]==1-F(17,14)*e>0
        for i in range(3):
            # Filler density 1+e*(3*|y_i|^2-1). Entries normalized by C*=8/15.
            H=[[F(0) if j==k else F(1)+(F(2,7) if i==3-j-k else -F(1,7))*e
                for k in range(3)] for j in range(3)]
            dot=lambda x,y:sum(x[j]*H[j][k]*y[k] for j in range(3) for k in range(3))
            for _ in range(14):
                p=[rng.randrange(0,9) for j in range(3)]
                q=[rng.randrange(0,9) for j in range(3)]
                if not sum(p) or not sum(q):continue
                p=[F(x,sum(p)) for x in p];q=[F(x,sum(q)) for x in q]
                t=[x-y for x,y in zip(p,q)];E=sum(x*x for x in t)
                assert W["lower"]*E<=-dot(t,t)<=W["upper"]*E
                d=dot(p,q)**2-dot(p,p)*dot(q,q)
                L,U=normalized_af_budget(3,3,"C",1,lo,hi,E,max(dot(p,p),dot(q,q)),F(4,5))
                assert L<=d<=U
                N+=1
    return N

def main():
    n=test_plane();q=test_cp2_bands()
    pc=0
    for L,u in product((0,1,4,8,16,25),(F(0),F(1,100),F(1,10),F(1))):
        d=cp2_tilted_countercontrol(L,u)
        Z=F(2,(L+1)*(L+2))
        y3=2/((L+F(3,2))*(L+F(5,2)))/Z
        y1=F(2,L+1)*sum(F((-1)**j*comb(L+1,j),1)/(F(3,2)+j)
                         for j in range(L+2))/Z
        assert d["y1"]==(1-u)*y1+u*F(8,15) and d["y3"]==(1-u)*y3+u*F(8,15)
        pc+=1
    X=cp2_tilted_countercontrol();assert X["lo"]>0 and X["quadratic"]>0
    assert product_window(((F(9,10),F(11,10)),(F(4,5),F(5,4))))==(F(18,25),F(11,8))
    assert signed_sector(4,2,"R",1,1,1)["R"]==0
    def B(U,V):
        return sum(F(len({i,j,*Y})==4,8) for i,j in product(U,V)
                   for Y in ((2,3),(0,1)))
    assert B((0,1),(0,1))==B((2,3),(2,3))==F(1,4)
    assert B((0,1),(2,3))==0
    print(f"{n} plane Jacobi/Beta multipliers; {q} anisotropic CP2 AF budgets; {pc} tilted integrals; 1 correlated AF failure")
    print("full support countercontrol quadratic",X["quadratic"],float(X["quadratic"]))

if __name__=="__main__":main()
