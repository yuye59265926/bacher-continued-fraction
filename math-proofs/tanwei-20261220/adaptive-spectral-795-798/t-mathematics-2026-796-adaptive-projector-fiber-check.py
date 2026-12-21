"""Author replay for #796/A319 in the same directory (SymPy 1.14 checked)."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import comb
from pathlib import Path
import runpy
import sympy as s

A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-adaptive-projector-fiber.py")))
center=A["center_certificate"]
fiber=A["affine_fiber_certificate"]
read=A["rayleigh"]
pick=A["separator"]
outer=A["outer"]
guess=A["rational_rank_one_fiber_diagonal"]
bound=A["grid_margin"]


def diag(x):
    return tuple(tuple(t if i==j else 0 for j in range(len(x))) for i,t in enumerate(x))


def characteristic(P,v,k):
    n=len(v)
    u=s.Matrix(v)
    M=2*s.Matrix(P)+u*u.T/u.dot(u)
    t=s.Symbol("t")
    q=s.Rational(read(P,v))
    expect=t**(n-k-1)*(t-2)**(k-1)*(t*t-3*t+2*(1-q))
    assert s.expand(M.charpoly(t).as_expr()-expect)==0
    return s.expand(expect)


def normsqr(X,Y):
    return sum((a-b)**2 for x,y in zip(X,Y) for a,b in zip(x,y))


def values(q):
    q=F(q)
    r=(D(1)+D(8)*D(q.numerator)/D(q.denominator)).sqrt()
    return (D(3)-r)/2,(D(3)+r)/2


def run():
    V=((-2,-1,2,1),(2,1,-1,2),(2,-1,-1,2),(1,1,-1,-1))
    d=4
    Y=(F(1,2),)*d
    P,Q=diag((1,1,0,0)),diag((0,0,1,1))
    assert center(4,2,V)==dict(kind='zero_dimensional',powers=(1,2,2,2,2,4),standard_monomials=12)
    assert fiber(4,2,V,Y)["standard_monomials"]==12
    assert [read(P,v) for v in V]==[read(Q,v) for v in V]==list(Y)
    for v in V:
        assert characteristic(P,v,2)==characteristic(Q,v,2)
    v,h=pick([P,Q],best=True)
    assert h>=bound(4,2)**2
    assert characteristic(P,v,2)!=characteristic(Q,v,2)
    E=tuple(tuple(int(i==j) for i in range(4)) for j in range(4))
    assert center(4,2,E)["kind"]=='positive_dimensional'
    B=s.Matrix([[0,0,1,s.I],[0,0,s.I,-1],[1,s.I,0,0],[s.I,-1,0,0]])
    assert B.rank()==2 and B**2==s.zeros(4)
    assert all(B[i,i]==0 for i in range(4))
    # This failure is not only complex: constant-diagonal real projectors.
    u=s.Symbol("u", real=True)
    R=s.Matrix([[s.cos(u),-s.sin(u)],[s.sin(u),s.cos(u)]])
    C=s.eye(4)/2+s.BlockMatrix([[s.zeros(2),R],[R.T,s.zeros(2)]]).as_explicit()/2
    assert (C*C-C).applyfunc(s.trigsimp)==s.zeros(4)

    samples=0
    for n in range(2,16):
        e=A["exponents"](n)
        assert len({e[i]+e[j] for i,j in combinations_with_replacement(range(n),2)})==comb(n+1,2)
    for x in ((F(3,5),F(4,5)),(F(1,3),F(2,3),F(2,3)),
              (F(1,2),)*4,(F(0),F(3,5),F(0),F(4,5))):
        N=len(x)
        candidates=guess(tuple(t*t for t in x[:-1]))
        assert len(candidates)==2**(sum(t!=0 for t in x)-1)
        assert outer(x) in candidates
        w,h=pick(candidates)
        assert h>0
        scores=[read(X,w) for X in candidates]
        assert len(set(scores))==len(candidates)
        for X,Y in combinations(candidates,2):
            assert (read(X,w)-read(Y,w))**2>=h*normsqr(X,Y)
            samples+=1
        for X in candidates:
            characteristic(X,w,1)
    assert guess((F(-1),)) == ()
    try:
        guess((F(1,3),))
    except ValueError:
        pass
    else:
        raise AssertionError("non-rational roots accepted")

    # Rank-one coordinate-first noise lower; last response truly equal,
    # fake first transcript always that at e0e0^T. Exact true spectra and
    # decimal root calculations checked separately from the analytic theorem.
    w=(1,3,4,0)
    P0=diag((1,0,0,0))
    z=(0,F(4,5),F(-3,5),0)
    for j in (8,16,32,64,128,256):
        t=F(1,j)
        a=(1-t*t)/(1+t*t); b=2*t/(1+t*t)
        p=outer((a,)+(tuple(b*v for v in z[1:])))
        q=outer((a,)+(tuple(-b*v for v in z[1:])))
        assert normsqr(p,q)==8*a*a*b*b
        assert characteristic(p,w,1)==characteristic(q,w,1)
        with localcontext() as ctx:
            ctx.prec=70
            err=2*D(b.numerator)**2/D(b.denominator)**2
            for e in E[:3]:
                assert read(p,e)==read(q,e)
                assert max(abs(i-j) for i,j in zip(values(read(p,e)),values(read(P0,e))))<err
    print("PASS #796/A319: 12-dimensional complex quotient at infinity and at actual four-probe fiber;", samples, "exact pair margins; 14 Sidon menus; 4 rank-one fibers; 6 true noisy spectral pairs; bad center and continuous real fiber.")


if __name__=="__main__":
    run()
