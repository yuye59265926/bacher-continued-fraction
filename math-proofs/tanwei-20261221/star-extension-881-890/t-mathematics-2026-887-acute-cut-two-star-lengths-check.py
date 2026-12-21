"""Cold replay #887 / A410. Only local dependency: t-tool-2026-cato-ball-support-cut.py."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
from itertools import combinations
import random

T = run_path(str(Path(__file__).with_name("t-tool-2026-cato-ball-support-cut.py")))

def power(m,a,n,b,q):
    # Independent test: maximum of the concave two-group power dual.
    A=2*(1-F(1,m))*a*a
    B=2*(1-F(1,n))*b*b
    L=(a+b)**2-A-B
    assert L>=0
    c=B-q*b*b
    h=A-B+L-q*(a*a-b*b)
    if L==0:
        return max(c,c+h)
    x=min(F(1),max(F(0),h/(2*L)))
    return c+h*x-L*x*x

def make_sep(m,a,n,b):
    D=(a+b)**2
    p=[a]*m+[b]*n; Q=[F(1,m)]*m+[-F(1,n)]*n
    C=T['star_caps'](p)
    quad=sum(Q[i]*Q[j]*C[i][j] for i in range(len(p)) for j in range(len(p)))
    A=2*(1-F(1,m))*a*a; B=2*(1-F(1,n))*b*b
    assert quad==2*(A+B-D)
    return A,B,D

def exact_witness(a,rows):
    for I,r2,q in rows:
        assert r2>=0 and q==r2/a[I[0]]**2
        m=len(I)
        if m==1:
            assert r2==0
        else:
            sij=2*r2*m/(m-1)
            assert sij<=4*a[I[0]]**2
            assert (m-1)*sij/(2*m)==r2
        assert all(r2<=(a[i]+a[j])**2 for i in I for j in range(len(a)) if j not in I)

def dcross(points):
    return [[sum((x-y)**2 for x,y in zip(p,r)) for r in points] for p in points]

def oned_ts(P,weights):
    assert sum(weights)==1 and min(weights)>0
    assert all(sum(w*p[j] for w,p in zip(weights,P))==0 for j in range(len(P[0])))
    assert all(sum(x*x for x in p)==1 for p in P)

def main():
    FEAS=T['two_class_feasible']
    C=T['strict_components']
    U=T['star_upper_certificate']; W=T['star_lower_witnesses']
    lower=upper=pts=0
    for m in range(1,8):
      for n in range(1,7):
       for b in (F(1,10),F(1,5),F(3,10),F(1,2),F(1),F(4,3),F(3),F(8)):
        a=F(1)
        A,B,D=make_sep(m,a,n,b)
        L=D-A-B; lo,hi=T['two_class_bracket'](m,a,n,b,21)
        assert hi-lo<=F(1,2**20)
        assert FEAS(m,a,n,b,hi)
        if hi!=lo:
            assert not FEAS(m,a,n,b,lo)
        if L>=0:
            for q in [lo,hi,F(1),F(11,8),F(7,4),F(2)]:
                assert FEAS(m,a,n,b,q)==(power(m,a,n,b,q)<=0)
                pts+=1
            upper+=1
        else:
            arms=tuple([a]*m+[b]*n)
            rows=W(arms)
            exact_witness(arms,rows)
            assert max(row[2] for row in rows)==hi==lo
            assert hi>D/(a*a+b*b)
            assert len(C(arms,hi))==2
            assert U(arms,hi)[0]
            lower+=1
        assert T['two_class_bracket'](n,b*7,m,a*7,21)==(lo,hi)

    # Three lengths with genuinely clipped long/middle block.
    a=(F(1),F(10),F(10),F(10),F(11),F(11)); q=F(121,100)
    ans,rows=U(a,q)
    assert ans and rows==(((0,),F(121),"single-length"),((1,2,3,4,5),q,"external-clip"))
    exact_witness(a,W(a))
    assert max(row[2] for row in W(a))==q
    assert not U(a,q-F(1,10_000))[0]

    # Tight graph equality: orthogonal opposite pairs, each authentic cert.
    P=[(1,0),(-1,0),(0,1),(0,-1)]
    oned_ts(P,[F(1,4)]*4)
    assert C([1]*4,1,dcross(P))==((0,1),(2,3))
    # A nonedge inside a genuinely connected, three-point minimal cert.
    P=[(F(1),F(0)),(-F(3,5),-F(4,5)),(F(7,25),F(24,25))]
    w=[F(11),F(30),F(25)]; w=[x/sum(w) for x in w]
    oned_ts(P,w)
    D=dcross(P)
    assert D[0][2]<2<D[0][1] and D[1][2]>2
    assert all(D[i][j]<4 for i,j in combinations(range(3),2))
    assert C([1]*3,1,D)==((0,1,2),)

    # "Not certified" cannot be negated. A single three-length Euclidean triangle.
    a=(F(1),F(2),F(3)); q=F(13,10)
    assert not U(a,q)[0] and C(a,q)==((0,1,2),)
    # A barycentric point on an actual 3-4-5 triangle.
    P=[(0,0),(3,0),(0,4)]
    D=dcross(P); assert D==[list(row) for row in T['star_caps'](a)]
    w=(F(53,100),F(29,100),F(9,50)); z=tuple(sum(p[i]*s for p,s in zip(P,w)) for i in range(2))
    assert all(sum((zi-pi)**2 for zi,pi in zip(z,p))<q*x*x for p,x in zip(P,a))

    # Direct Hilbert observations: for sufficient declared caps, every
    # produced exact positive support lives in a single strict component, even at equality.
    rng=random.Random(887); nv=0; cut=0
    for _ in range(320):
        # Euclidean unit Pythagorean directions in a rational plane.
        t=[F(rng.randint(-9,9),rng.randint(1,9)) for _ in range(3)]
        P=[((1-v*v)/(1+v*v),2*v/(1+v*v)) for v in t]
        det=lambda x,y: x[0]*y[1]-x[1]*y[0]
        w=[det(P[1],P[2]),det(P[2],P[0]),det(P[0],P[1])]
        if not (min(w)>0 or max(w)<0):
            continue
        w=[x/sum(w) for x in w]; oned_ts(P,w)
        D=dcross(P)
        assert C([1]*3,1,D)==((0,1,2),)
        nv+=1
        # Double in orthogonal subspaces; each known support must survive as an island.
        X=[p+(F(0),F(0)) for p in P]+[(F(0),F(0))+p for p in P]
        oned_ts(X,[x/2 for x in w]*2)
        assert C([1]*6,1,dcross(X))==((0,1,2),(3,4,5))
        cut+=1
    assert nv>50
    print("two-length profiles",lower+upper,"non-Euclidean",lower,"Euclidean",upper,
          "independent rational power tests",pts)
    print("rational Hilbert supports",nv,"orthogonal cuts",cut,
          "three-length exact 121/100, certificate-incompleteness and nonclique controls pass")

if __name__ == "__main__":
    main()
