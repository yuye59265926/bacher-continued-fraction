"""Author cold replay for #900; A423 only, no third-party modules."""
from fractions import Fraction as Q
from itertools import permutations
from random import Random
from pathlib import Path
import runpy

A=runpy.run_path(str(Path(__file__).with_name(
    "t-tool-2026-shape-bernstein-copositive.py")))
K=A["K"]; c=A["C"]


def det3(M):
    out=K(0)
    for p in permutations(range(3)):
        x=K((-1)**sum(p[i]>p[j] for j in range(3) for i in range(j)))
        for i in range(3):
            x*=M[i][p[i]]
        out+=x
    return out


def actual_tests():
    rng=Random(900423)
    positive=0
    for i in range(150):
        a,b,d=(Q(rng.randrange(1,12),rng.randrange(1,9)) for _ in range(3))
        t=a*Q(rng.randrange(0,12),12)
        r0=(a-t,b+t,d+t)
        ext=Q(rng.randrange(0,7),rng.randrange(1,10))
        D0=((0,a+b,a+d),(a+b,0,b+d),(a+d,b+d,0))
        r0=tuple(r+ext for r in r0)
        R=max(max(r0),a+b,a+d,b+d)/2
        D=[[K(0) if j==k else D0[j][k]/R+c for k in range(3)] for j in range(3)]
        r=[x/R+c for x in r0]
        G=[[(r[j]*r[j]+r[k]*r[k]-D[j][k]*D[j][k])/2 for k in range(3)]
           for j in range(3)]
        assert G[0][0]>0 and G[0][0]*G[1][1]-G[0][1]*G[0][1]>0
        assert det3(G)>0
        positive+=1
    return positive


def controls():
    minp=A["min_product"]
    assert minp([[0]*4 for _ in range(4)],((0,1),(2,3)))[0]==0
    M=[[1,-1,0],[-1,1,0],[0,0,0]]
    assert minp(M,((0,1,2),))[0]==0
    # Product-simplex interior min: (w0-w1)^2+(w2-w3)^2.
    M=[[1,-1,0,0],[-1,1,0,0],[0,0,1,-1],[0,0,-1,1]]
    val,w=minp(M,((0,1),(2,3)))
    assert val==0 and w==(Q(1,2),)*4
    edge=(((0,),(1,)),)
    def mv(u,v): return [[(u[0]-Q(1,2))*(v[0]-Q(1,2))]]
    assert A["cover"](edge,mv,((0,),),0)["status"]=="unresolved"
    good=A["cover"](edge,mv,((0,),),2)
    assert good["status"]=="complete" and good["zero_diagonals"]==((Q(1,2),),)
    assert A["cover"](edge,lambda u,v:[[-1]],((0,),))["status"]=="negative_vertex"


def main():
    four=A["four_tree_certificate"]()
    assert four=={"status":"complete","counts":((207,104,9),(185,93,9),(79,40,7)),
                  "mixed_controls":439,"zero_diagonals":((1,1,1,0),)}
    S=A["S0"]
    v,w=A["min_product"](A["tripod_mixed"](S,S),((0,1,2),))
    assert v==0 and w==(Q(1,3),)*3
    M=A["tripod_mixed"](S,S)
    assert M[0][0]>0 and M[0][0]==M[1][1]
    assert M[0][0]+2*M[0][1]==0   # exactly one null dimension
    controls()
    n=actual_tests()
    print("PASS #900:",four)
    print(n,"actual quartet Gram determinants and 6 exact solver/coverage controls.")


if __name__=="__main__":
    main()
