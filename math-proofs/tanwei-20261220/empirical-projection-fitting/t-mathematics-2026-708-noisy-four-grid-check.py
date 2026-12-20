"""Exact author replay for #708/A231, Python standard library only."""
from fractions import Fraction as F
from importlib.util import spec_from_file_location,module_from_spec
from itertools import combinations_with_replacement,product
from pathlib import Path
import sys
try:
    import t_tool_2026_noisy_four_grid as t
except ModuleNotFoundError:
    name="t_tool_2026_noisy_four_grid"
    spec=spec_from_file_location(name,
        Path(__file__).with_name("t-tool-2026-noisy-four-grid.py"))
    t=module_from_spec(spec)
    sys.modules[name]=t
    spec.loader.exec_module(t)


def check_tails():
    c=0
    for x in combinations_with_replacement(range(-2,4),4):
        mean=F(sum(x),4)
        X=tuple(v-mean for v in x)
        for r in range(6):
            N=r+2
            for B in combinations_with_replacement(X,r):
                a=sorted(2*B+X,reverse=True)
                S=[sorted(B+(v,-v),reverse=True) for v in X]
                for l in range(N+1):
                    assert sum(sum(s[:l]) for s in S)*F(1,4)>=sum(a[:2*l])*F(1,2)
                    c+=1
    return c


def main():
    n=check_tails()
    a=t.example()
    assert (a.reference_aux,a.snapped_cube_min,a.free_grid_lower,
            a.examined_cube_laws,a.gap)==(F(6,5),F(7,5),F(35,29),11,F(1,145))
    V=list(product((0,1),repeat=3))
    D=[]
    for c in combinations_with_replacement(range(8),5):
        if len(set(c))>4 or any(sum(V[i][j] for i in c)!=3 for j in range(3)):
            continue
        E=0
        for j in range(3):
            P=[sum(V[i])-2*V[i][j] for i in c]
            E+=sum(z*z for z in P)-4*max(P)+4
        D.append(F(E,5)-F(6,5))
    assert sorted(D)==sorted([F(3,5)]*4+[F(7,5)]*3+[F(9,5)]+[F(1,5)]*3)
    X=((0,0,0),(0,1,1),(1,0,1),(1,1,0))
    w=(F(1,8),F(3,8),F(1,8),F(3,8))
    R=[((1,0,0),(0,0,1,1)),((0,1,0),(0,1,1,1)),
       ((0,0,1),(1,1,2,2)),((1,-1,1),(-2,0,2,7))]
    Y,c,H,b=t.mirror_round(X,w,R,4,3)
    assert c<=b and len(Y)<=4 and all((4*q).denominator==1 for z,q in Y)
    e=t.mirrors(t.law(X,tuple(F(i,10) for i in (1,3,3,3))),5)
    assert sorted(map(len,e))==[4,4,4,5]
    print("PASS",n,"integer tail inequalities; 11 cube competitors; "
          "positive exact six-row gap; 4-site rounding and support boundary")


if __name__=="__main__":
    main()
