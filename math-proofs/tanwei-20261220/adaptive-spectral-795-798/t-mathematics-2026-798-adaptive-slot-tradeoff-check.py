"""Author cold replay for #798/A321; Python standard library only."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path
import random
import runpy

ROOT=Path(__file__).parent
A=runpy.run_path(str(ROOT/"t-tool-2026-adaptive-slot-tradeoff.py"))
B=runpy.run_path(str(ROOT/"t-tool-2026-resonant-adaptive-magnitudes.py"))
unit,dist,dot,norm=A["unit"],A["phase_dist"],A["dot"],A["norm"]
e=B["basis"]


def test_decode():
    r=random.Random(798)
    count=0
    routes=set()
    for n in range(2,8):
        T=B["thresholds"](n)
        for k in range(n):
            for s in (-1,1):
                x=[D(0)]*n
                for j in range(k):
                    x[j]=T[j]/(80+10*j)*r.choice((-2,-1,1,2))
                x[k]=D(s)
                for j in range(k+1,n):
                    x[j]=D(r.randrange(-3,4))/19
                x=unit(x)
                for eps in (D(0),T[0]*D('1e-22')):
                    calls=[]
                    def oracle(w):
                        calls.append(w)
                        v=B["spectrum_rank_one_resonant"](x,w)
                        d=eps*(-1)**len(calls)
                        return ((v[-1]+d)-(v[-2]-d))/2
                    y,len_used,j=A["recover_two_fixed"](n,oracle,precision=100)
                    assert len_used==n==len(calls)
                    c=D(1)/D(2).sqrt()
                    assert dist(calls[0],e(n,0))<D('1e-95')
                    assert dist(calls[1],(c,c)+(D(0),)*(n-2))<D('1e-95')
                    if n>=3:
                        exp="plane-anchor" if k<2 else (k+1 if k<n-1 else None)
                        assert j==exp,(k,n,j,exp)
                    assert dist(x,y)<=D(1000)*eps/T[0]+D('1e-70'),(n,k,eps,dist(x,y))
                    count+=1; routes.add(j)
    return count,routes


def test_fixed():
    count=0
    for n in range(2,9):
        c,p=A["fixed_frame_certificate"](n)
        assert c*2==comb(2*n-2,n-1) and p>0
        count+=c
    V=A["fixed_frame"](4,(F(1,11),F(2,5),F(3,7),F(6,5),F(5,3),F(9,2)))
    assert len(V)==6
    c,p=A["fixed_frame_certificate"](4,tuple(w[1] for w in V))
    assert c==10 and p>0
    for n in range(2,10):
        assert A["min_query_count"](n,0)==2*n-2
        for k in range(1,n):
            assert A["min_query_count"](n,k)==(n+1 if k<n-2 else n)
    return count+c


def test_suffix():
    count={}
    for n,m in ((4,3),(5,3),(6,3),(7,3),(7,5),(8,3)):
        r=n-m
        h,d=e(n,0),e(n,1)
        N=tuple(e(n,j) for j in range(m,n))
        # These prefix rows are genuinely independent; d is dual to its first row;
        # h is perpendicular to that same row. Nonorthogonal physical controls.
        V=(unit(tuple(a+b for a,b in zip(e(n,1),e(n,2)))),
           unit(tuple(a+b for a,b in zip(e(n,0),e(n,2)))),
           unit(tuple(a-b for a,b in zip(e(n,0),e(n,2)))))+tuple(e(n,j) for j in range(3,m))
        for eps in (D('1e-10'),D('1e-18'),D('1e-29')):
            t=(eps.sqrt()**3).sqrt()
            p=tuple((1-t*t).sqrt()*a+t*b for a,b in zip(h,d))
            for lam in (D(0),eps.sqrt().sqrt()/10,D(1)):
                def controller(readings):
                    j=len(readings)-m
                    a=D(-1 if sum(readings)%1>D('0.2') else 1)
                    # Suffix genuinely depends on previous records through a.
                    return unit(tuple(D(2)*x+a*y+lam*z for x,y,z in zip(h,d,N[j])))
                y=[abs(dot(p,v)) for v in V]
                W=[]
                for j in range(r):
                    w=controller(y)
                    W.append(w)
                    y.append(abs(dot(p,w)))
                p0,q,label=A["restricted_witness"](h,d,N,W,eps)
                assert dist(p,p0)==0 and dist(p,q)>t/(17*r)
                assert abs(norm(p0)-1)<D('1e-95') and abs(norm(q)-1)<D('1e-95')
                replay=[]
                for w in V:
                    k=len(replay)
                    replay.append(y[k])
                    assert max(abs(q0-q1) for q0,q1 in zip(B["spectrum_rank_one_resonant"](p0,w),B["spectrum_rank_one_resonant"](q,w)))<=eps
                for j in range(r):
                    w=controller(replay)
                    assert w==W[j]
                    k=len(replay)
                    fake=B["spectrum_rank_one_resonant"](p0,w)
                    actual=B["spectrum_rank_one_resonant"](q,w)
                    assert max(abs(a-b) for a,b in zip(fake,actual))<=eps
                    replay.append(y[k])
                count[label]=count.get(label,0)+1
    assert len(count)==2
    return count


if __name__=="__main__":
    with localcontext() as ctx:
        ctx.prec=100
        n,routes=test_decode()
        c=test_fixed()
        d=test_suffix()
        print("PASS #798/A321:",n,"n-read fixed-two exact/noisy demos;",len(routes),"route types;",
              c,"exact positive Vandermonde split normals;",d,"true common-suffix controls.")
