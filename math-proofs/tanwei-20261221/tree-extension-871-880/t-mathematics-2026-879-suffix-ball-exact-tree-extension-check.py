"""Cold replay for #879; requires only its sibling A402 (standard library)."""
from fractions import Fraction as Q
from itertools import product,combinations
from pathlib import Path
import runpy
M=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-suffix-ball-tree-extension.py")))
test,amp,br=(M[k] for k in ("certificate","tree_amplitudes","bracket"))


def main():
    sqr=M["sqrt_interval"];profiles=rows=paircount=0
    # Singleton bounds & total Euclidean radius pass, but prefix consumption fails.
    assert 4<=4 and Q(9,4)<=9 and 4+Q(9,4)<=9
    s,t=test([2,1],[4,Q(9,4)])
    assert s=="no" and t[0][2]==0 and t[1][1]==-Q(5,4)
    assert test([2,1],[1,Q(25,4)])[0]=="yes"
    assert test([2,1],[4,1])[0]=="yes"
    for A,B in [([1,1],2),([1,1],3),([1,2,1],[2,1,3]),
                 ([Q(1,3),2,Q(4,3),3],[3,2,1,2]),([3,2],[1,1])]:
        L,D=amp(A,B);A0,up=br(A,B,Q(1,1<<35))
        assert up-A0<=Q(1,1<<35)
        if A==[1,1] and B==2:assert A0<=Q(81,56)<=up
        if any(D):
            cap=up+Q(1,1000)
            Z=M["reconstruct"](L,[x/cap for x in D])
            for C,z in zip(Z,D,strict=True):
                lo,hi=sqr(z/cap,128)
                # Enclosures contain the independently enclosed normalization.
                assert sum(x for x,y in C)<=hi and sum(y for x,y in C)>=lo
            for j,a in enumerate(L):
                assert sum(Z[k][j][1]**2 for k in range(j,len(L)))<=a*a+Q(1,1<<100)
            if A0:
                assert M["tree_certificate"](A,B,A0)[0]=="no"
        B=[B]*len(A) if isinstance(B,int) else B
        words=list(product(*(range(x) for x in B[::-1])))
        for u,v in combinations(words,2):
            k=len(L)-next(i for i in range(len(L)) if u[i]!=v[i])
            g=Q(2*B[k-1],B[k-1]-1)*D[k-1]+2*sum(D[:k-1])
            assert g==4*sum(L[:k])**2
            paircount+=1
        profiles+=1;rows+=len(L)
    vals={}
    for b in (2,3,7):
        for rho in (Q(21,20),Q(3,2),Q(2),Q(3),Q(7)):
            U=M["geometric_limit_squared"](b,rho)
            assert 2*Q(b-1,b)<U<8
            D0=2*(b-1)*(rho+1)/((rho-1)*(b-Q(1,rho**2)))
            E0=4*(b-1)/((rho-1)*(b-Q(1,rho)))
            H=48;A=[rho**k for k in range(H)]
            _,D=amp(A,b)
            assert all(x==D0*a*a-E0*a+(E0/rho-D0/rho**2)/b**k
                       for k,(x,a) in enumerate(zip(D,A,strict=True),1))
            assert min(M["geometric_barrier"](b,rho,H))>0
            w=[1/a**2 for a in A]
            num=sum(sqr(d*z,96)[0] for d,z in zip(D,w,strict=True))
            den=sum(a*sqr(sum(w[j:]),96)[1] for j,a in enumerate(A))
            interval=br(A,b,Q(1,1<<22))
            assert (num/den)**2<=interval[1]<U
            if b==2 and rho in (2,3):
                vals[rho]=interval
            profiles+=1;rows+=H
    for b,rho,multipliers in ((2,Q(21,20),(1,2,1,5,1,1,7,1)),
                              (8,Q(7,5),(1,1,1,3,2,1,1,1,1)),
                              (3,Q(2),(4,2,1,1,1,2))):
        A=[Q(1)]
        for v in multipliers:A.append(A[-1]*v*rho)
        U=M["geometric_limit_squared"](b,rho)
        e=M["stretch_barrier"](A,b,rho)
        assert min(e)>0 and M["tree_certificate"](A,b,U)[0]=="yes"
        # A sparser, genuinely different branching schedule achieves <= same cap.
        assert M["tree_certificate"](A,[1+(i%max(1,b)) for i in range(len(A))],U)[0]=="yes"
        profiles+=1;rows+=len(A)
    try:M["stretch_barrier"]([1,1],2,Q(3,2))
    except ValueError:pass
    else:raise AssertionError("must check ratio assumption")
    assert M["geometric_limit_squared"](2,2)==Q(18,7)
    assert M["geometric_limit_squared"](2,3)==Q(32,17)
    assert vals[2][0]>Q(5,2) and vals[3][0]>Q(9,5)
    print("cold #879 profiles",profiles,"actual layer rows",rows,"true leaf pairs",paircount,
          "binary H=48 squared opt (rho=2,3)",*(round(float(vals[k][0]),8) for k in (2,3)))


if __name__=="__main__":main()
