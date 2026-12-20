"""Exact finite observable Horn witnesses for the five-cycle refresh example.

This specialized tool checks the central reflection matrices of the C5
observation law in #556, after stripping a rational refresh 0 <= t <= 16/25.
It does not infer the target law from data, or decide reversible HMM
realizability from a successful finite window.

    python horn_reflection_words.py demo
    python horn_reflection_words.py test 633/1000 --max-depth 100
    python horn_reflection_words.py bracket --bits 48

All arithmetic in the finite test and threshold brackets is rational.
Python standard library only.
"""
from fractions import Fraction as Q
from argparse import ArgumentParser
import json


BOUND=Q(16,25)
D=Q(1,25)
L=Q(4,25)
P=Q(1,5)


def _advance(t,x,y):
    delta=BOUND-t
    return ((delta+4*D)*x+delta*D*y)/5,(5*x+4*D*y)/5


def _initial(t):
    delta=BOUND-t
    return (delta+4*D)/5,Q(1)


def horn_margin(t,depth):
    """Horn pairing for the normalized 5x5 central reflection table."""
    t=Q(t)
    if not 0<=t<=BOUND or not isinstance(depth,int) or depth<1:
        raise ValueError("require 0 <= t <= 16/25 and positive integer depth")
    x,y=_initial(t)
    for _ in range(depth-1):
        x,y=_advance(t,x,y)
    q=x/y
    margin=5*(D+q)**2-Q(16,1375)
    scale=P*(y/(1-t)**depth)**2
    return dict(depth=depth,ratio=q,normalized_margin=margin,
                observed_margin=scale*margin,observed_scale=scale)


def words(center,depth):
    if not 0<=center<5 or depth<1:
        raise ValueError("bad center or depth")
    W=[]
    for b in range(5):
        w=[center,b]
        while len(w)<=depth:
            w.append((w[-2]+2)%5)
        W.append(tuple(w[1:]))
    return tuple(W)


def horn_witness(t,max_depth=100,center=0):
    t=Q(t)
    if not 0<=t<=BOUND or not isinstance(max_depth,int) or max_depth<1:
        raise ValueError("invalid refresh or search cap")
    x,y=_initial(t)
    for depth in range(1,max_depth+1):
        q=x/y
        if 5*(D+q)**2<Q(16,1375):
            Z=horn_margin(t,depth)
            Z.update(center=center,suffixes=words(center,depth),checked=max_depth)
            return Z
        x,y=_advance(t,x,y)
    return dict(depth=None,checked=max_depth,normalized_margin=None)


def passes_all_centers(t):
    """Exact threshold test in this particular family, not an HMM existence test."""
    t=Q(t)
    if not 0<=t<=BOUND:
        raise ValueError("refresh outside example range")
    return (Q(26,25)-t)**2>=Q(729,4400)


def threshold_bracket(bits=48):
    if not isinstance(bits,int) or bits<1:
        raise ValueError("bits must be a positive integer")
    lo,hi=Q(0),Q(1)
    for _ in range(bits):
        t=(lo+hi)/2
        if t<=BOUND and passes_all_centers(t):
            lo=t
        else:
            hi=t
    return lo,hi


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("demo","test","bracket"))
    p.add_argument("t",nargs="?")
    p.add_argument("--max-depth",type=int,default=100)
    p.add_argument("--bits",type=int,default=48)
    a=p.parse_args()
    try:
        if a.mode=="demo" and a.t is None:
            out=dict(threshold=threshold_bracket(a.bits),witness=horn_witness(Q(633,1000),a.max_depth))
        elif a.mode=="test" and a.t is not None:
            out=horn_witness(a.t,a.max_depth)
        elif a.mode=="bracket" and a.t is None:
            out=dict(threshold=threshold_bracket(a.bits))
        else:
            raise ValueError("test needs t; demo and bracket do not")
        print(json.dumps(out,default=str))
    except (ValueError,TypeError,ArithmeticError) as e:
        p.error(str(e))


if __name__=="__main__":
    main()
