"""A350: actual floor(9m/4) zero couplings.

raw9(d=5/6): two triplet pairs, one free row and column, 20 marked cells.
floor_table(m): exact rational M, z=floor(9m/4), certified bound on m*rho.
Requires A348 in the same directory and m>=40 for this routine.
exact4(m): algebraic closed form when 4 divides m; no file dependency.
Pair (u,v) denotes u+v*sqrt(3), entry pair over common denominator pair.
The exact4 witness is globally optimal for m>=224, not asserted for all m.
"""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
import runpy


def raw4():
    return [[F(0)]+[F(-1)]*3]+[[F(-1)]+[F(-1) if i==j else F(1,2)
            for j in range(3)] for i in range(3)]


def raw9(d=F(5,6)):
    """d can be changed for experiments. Norm and 20 marks claim for 5/6."""
    d=F(d)
    H=[[F(0)]*9 for _ in range(9)]
    # High vertices 0,1; their low triplets 2:5,5:8; free vertex 8.
    for g in range(2):
        L=tuple(range(2+3*g,5+3*g))
        for i,j in enumerate(L):
            H[g][j]=H[j][g]=F(-1)
            H[8][j]=H[j][8]=(F(1,2) if i<2 else F(-1))
    p=(1,-1,0); q=(1,1,-2)
    a=-2+d/3
    for g in range(2):
        for h in range(2):
            for i in range(3):
                for j in range(3):
                    H[2+3*g+i][2+3*h+j]=(a*F(p[i]*p[j],2) if g==h else 0)\
                        + d*(1 if g!=h else -1)*F(q[i]*q[j],6)
    return H


def floor_table(m):
    if type(m) is not int or m<40:
        raise ValueError("requires an integer m>=40")
    b=m%4
    a=(m-9*b)//4
    assert a>=0 and 4*a+9*b==m
    H=[raw4() for _ in range(a)]+[raw9() for _ in range(b)]
    u=1<<(m.bit_length()+4)
    t=F(isqrt(3*u*u)+1,u)
    run=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-uniform-zero-menu.py")))
    out=run["center"](H,[t]*len(H))
    assert out["zero_count"]==9*m//4
    return out


def exact4(m):
    if type(m) is not int or m<4 or m%4:
        raise ValueError("requires a positive multiple of 4")
    h=m//4
    den=(F(m-4),F(1))
    zero=(F(0),F(0))
    y=(F(h-1,h),F(1,h))
    one=(F(1),F(0))
    a=(F(3*(h-1),2*h),F(1,2*h))
    b=(F(h-1,h),F(1,3*h))
    def numerator(i,j):
        if not(0<=i<m and 0<=j<m):
            raise IndexError("entry out of range")
        g,r=divmod(i,4); k,s=divmod(j,4)
        if r==0 and s==0: return y
        if r==0 or s==0: return zero if g==k else one
        if g!=k: return b
        return zero if r==s else a
    return {"m":m,"zero_count":9*h,"denominator":den,"entry_numerator":numerator,
            "scaled_rho_numerator":(F(0),F(m)),"optimality_proved":m>=224}
