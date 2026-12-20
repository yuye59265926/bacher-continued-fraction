"""A185: actual nonnegative labels for one-dimensional normal slope intervals.

All tags are affine in the same current p; no product of separately
chosen slope marginals is used. Standard library exact rational arithmetic.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial

def interval_box_volume(lo,hi,tags):
    """Volume of {(p,t): lo<=p<=hi, 0<=t_j<=A_j+B_j*p}."""
    lo,hi=Q(lo),Q(hi)
    tags=tuple((Q(a),Q(b)) for a,b in tags)
    if hi<lo:
        raise ValueError("reversed interval")
    if any(min(a+b*lo,a+b*hi)<0 for a,b in tags):
        raise ValueError("negative tag on true interval")
    poly=[Q(1)]
    for a,b in tags:
        new=[Q(0)]*(len(poly)+1)
        for i,c in enumerate(poly):
            new[i]+=a*c
            new[i+1]+=b*c
        poly=new
    return sum((c*(hi**(j+1)-lo**(j+1))/(j+1) for j,c in enumerate(poly)),Q(0))

def common_interval_mixed(colors, marks, E):
    """Normalized mixed volume of the actual lifted intervals.

    colors contains (lo_i,hi_i,A_i). E is one mark-slope array common to
    all colors, and marks is the list of shadow labels with repetitions.
    All arrays here are zero-based.
    """
    E,marks=tuple(map(Q,E)),tuple(marks)
    d=len(marks)+1
    colors=tuple((Q(lo),Q(hi),tuple(map(Q,A))) for lo,hi,A in colors)
    if len(colors)!=d or any(len(A)!=len(E) for lo,hi,A in colors):
        raise ValueError("arity, dimension or common label count is invalid")
    if any(not isinstance(j,int) or not 0<=j<len(E) for j in marks):
        raise ValueError("invalid label")
    for lo,hi,A in colors:
        interval_box_volume(lo,hi,zip(A,(-e for e in E)))
    total=Q(0)
    for bits in product((0,1),repeat=d):
        subset=[color for take,color in zip(bits,colors) if take]
        left=sum(lo for lo,hi,A in subset)
        right=sum(hi for lo,hi,A in subset)
        widths=[(sum(A[j] for lo,hi,A in subset),-E[j]) for j in marks]
        total+=(-1)**(d-sum(bits))*interval_box_volume(left,right,widths)
    return total/factorial(d)

def offset_interval_atoms(colors, marks, E):
    """Exact normal-plane atomic measure for interval bodies.

    colors contains (lo_i,hi_i,c_i,A_i). Returns positive (center, weight).
    At any other w every active interval has collapsed to an endpoint.
    """
    colors=tuple((Q(l),Q(r),Q(c),tuple(map(Q,A))) for l,r,c,A in colors)
    E,marks=tuple(map(Q,E)),tuple(marks)
    if len(colors)!=len(marks)+1 or any(len(A)!=len(E) for l,r,c,A in colors):
        raise ValueError("invalid arrays")
    for l,r,c,A in colors:
        interval_box_volume(l,r,zip(A,(-e for e in E)))
    weights=[]
    for w in sorted(set(c for l,r,c,A in colors)):
        active=[(l if w<=c else r,r if w>=c else l,A) for l,r,c,A in colors]
        value=common_interval_mixed(active,marks,E)
        if value<0:
            raise ArithmeticError("negative mixed volume")
        if value:
            weights.append((w,value))
    return tuple(weights)

if __name__=="__main__":
    B=((0,1,0,(1,)),(0,2,0,(3,)))
    assert offset_interval_atoms(B,(0,),(1,))==((0,Q(3,2)),)
    assert interval_box_volume(0,2,((3,-1),))==4
    print("A185 true labeled interval: OK")
