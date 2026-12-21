"""Author cold replay for #803/A326. Standard library + same-dir A325."""
from fractions import Fraction as F
from pathlib import Path
import runpy

ROOT=Path(__file__).parent
A=runpy.run_path(str(ROOT/"t-tool-2026-mixed-face-bernstein.py"))
B=runpy.run_path(str(ROOT/"t-tool-2026-bernstein-local-defect.py"))
mixed,value=A["mixed_symbol"],A["evaluate"]
bcoef,full,sh=B["bernstein_coeff"],B["min_bernstein"],B["shift"]


def coercive():
    P={(4,0):16,(2,1):-4,(0,2):1}
    Q=mixed(P,(F(1,2),))
    assert Q=={(4,0):F(16),(2,0):F(-24),(2,1):F(-4),(0,2):F(1),(0,0):F(3)}
    assert A["normal_cap"](P,Q,1,F(1,2))==54
    assert value(A["normal_slice"](Q,1,(2,)),(1,))==-9
    assert value(A["normal_slice"](Q,1,(0,)),(F(0),))==3
    f=sh(P,(-F(1,2),0))
    out=[]
    for N in (64,144,256):
        b,(i,j)=full(f,N)
        out.append(j)
        assert abs(float(N*N*b)+9)<1.7
        assert j in (1,2,3)
        b0=min(bcoef(f,N,(i,0)) for i in range(N+1))
        assert b<b0
    assert out[-1]==2
    for N,sq in ((4096,64),(16384,128),(65536,256)):
        for jj in (0,1,2,3,4):
            for y0 in (-1,0,1):
                a=N//2+y0*sq
                coeff=N*N*bcoef(f,N,(a,jj))
                assert abs(coeff-value(Q,(y0,jj)))<F(1,2)


def multiple_normals():
    P={(4,0,0):16,(0,2,0):1,(0,0,2):1,(0,1,1):-1,(2,1,0):2,(2,0,1):3}
    Q=mixed(P,(F(1,2),))
    expected=P|{(2,0,0):-24,(0,1,0):-F(3,2),(0,0,1):-F(7,4),(0,0,0):3}
    assert Q==expected
    f=sh(P,(-F(1,2),0,0))
    d=0
    for N,sq in ((6400,80),(25600,160),(102400,320)):
        for y in (-1,F(1,2),1):
            for v,w in ((0,0),(1,0),(1,2),(2,1)):
                a=N//2+int(y*sq)
                gap=N*N*bcoef(f,N,(a,v,w))-value(Q,(y,v,w))
                assert abs(gap)<F(80,sq)
                d+=1
    return d


def escaping():
    # Independent exact coefficient from expanded polynomial, then fast proof formula.
    f={(2,0):1,(1,0):-1,(0,0):F(1,4),(2,1):2,(1,1):-2,(0,1):F(1,2),(0,4):1}
    L=0
    for N in (4,8,15,21,24,33):
        for a in range(N+1):
            for b in range(N-a+1):
                assert bcoef(f,N,(a,b))==A["counter_coefficient"](N,a,b)
                L+=1
        assert full(f,N)==A["counter_minimum"](N)
    for N,S in ((4096,16),(32768,32),(262144,64)):
        b,(a,j)=A["counter_minimum"](N)
        R=S*S
        assert abs(F(j,R)-F(1,2))<F(1,S)
        assert abs((b+F(1,4*(N-1)))*(N*S)+F(3,16))<F(1,5*S)
    return L


if __name__=="__main__":
    coercive()
    t=multiple_normals()
    c=escaping()
    print("PASS #803/A326: 3 complete coercive grids, 45 mixed exact-grid coefficients,",
          t,"two-normal comparisons,",c,"independent degenerate coefficients,",
          "6 exact minima and 3 escaping-layer scales.")
