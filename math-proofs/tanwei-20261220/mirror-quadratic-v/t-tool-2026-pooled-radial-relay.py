"""A243. Exact rational bracket for symmetric two-ray squared W2.

Usage: bracket_w2([(0,0), ("1/2","3/4"), (1,1)], "1/2", "1/5", 32).
Knots encode the strictly positive piecewise constant radial density by its CDF.
k is the dot product of outward rays, 0<k<1. Both rays have common length.
t is mass moved between the two outer endpoints, 0<t<1. Costs are Euclidean.
Returns a rigorous interval (lo,hi), a midpoint objective estimate, and the
exact discrete isotonic values. The latter are computational data, not a
physical continuous coupling. Standard library only; use rationals, not floats.
"""
from bisect import bisect_right
from fractions import Fraction as F

def rational(x):
    if isinstance(x, float):
        raise TypeError("use exact rational data, not floats")
    return F(x)

class RadialCDF:
    def __init__(self, knots):
        pairs = tuple((rational(x), rational(y)) for x, y in knots)
        if len(pairs) < 2 or pairs[0] != (0,0) or pairs[-1][1] != 1:
            raise ValueError("CDF knots must start at (0,0) and end at mass 1")
        self.x, self.mass = tuple(zip(*pairs))
        if any(x >= y for row in (self.x, self.mass)
               for x, y in zip(row, row[1:])):
            raise ValueError("CDF knots must increase strictly in radius and mass")
        self.l = self.x[-1]
        self.density = tuple((b-a)/(v-u) for u,v,a,b in
                             zip(self.x,self.x[1:],self.mass,self.mass[1:]))
        self.m, self.M = min(self.density), max(self.density)
        B = [F(0)]
        for x,y,a,b in zip(self.x,self.x[1:],self.mass,self.mass[1:]):
            B.append(B[-1]+(x+y)*(b-a)/2)
        self.b = tuple(B)

    def _segment(self, row, s):
        return min(len(row)-2, max(0, bisect_right(row,s)-1))

    def value(self,x):
        i=self._segment(self.x,x)
        return self.mass[i]+(x-self.x[i])*self.density[i]

    def inv(self,p):
        i=self._segment(self.mass,p)
        return self.x[i]+(p-self.mass[i])/self.density[i]

    def primitive(self,p):
        i=self._segment(self.mass,p)
        q=p-self.mass[i]
        return self.b[i]+self.x[i]*q+q*q/(2*self.density[i])

def _root(K, k, Z, U, a, b):
    # Root of the summed derivative over [a,b). Its internal breakpoints
    # are exactly the positive radius-CDF offsets below 1.
    def g(c):
        return sum((k*Z[i]-K.inv(U[i]-c) for i in range(a,b)), F(0))
    knots=sorted({F(0),F(1)} |
                 {U[i]-p for i in range(a,b) for p in K.mass[1:-1]
                  if 0<U[i]-p<1})
    lo,hi=0,len(knots)-1
    gl,gh=g(knots[lo]),g(knots[hi])
    if gl>0 or gh<0:
        raise ArithmeticError("pooled root not bracketed")
    while hi-lo>1:
        mid=(lo+hi)//2
        gm=g(knots[mid])
        if gm<0:
            lo,gl=mid,gm
        else:
            hi,gh=mid,gm
    return knots[lo] - gl*(knots[hi]-knots[lo])/(gh-gl)

def bracket_w2(knots, k, t, cells=32):
    """Return a dict of exact Fractions and the discrete isotone profile."""
    K=RadialCDF(knots)
    k,t=rational(k),rational(t)
    if not (0<k<1 and 0<t<1):
        raise ValueError("require 0<k<1 and 0<t<1")
    if isinstance(cells,bool) or not isinstance(cells,int) or cells<1:
        raise ValueError("cells must be a positive integer")
    lam=(1-t)/2
    h=t/lam
    q=min(h,F(1))
    d=K.l/cells
    Z=tuple((F(i)+F(1,2))*d for i in range(cells))
    U=tuple(K.value(z) for z in Z)
    blocks=[]
    for i in range(cells):
        blocks.append((i,i+1,U[i]-K.value(k*Z[i])))
        while len(blocks)>1 and blocks[-2][2]>blocks[-1][2]:
            a,_,_=blocks[-2]
            _,b,_=blocks[-1]
            blocks[-2:]=[(a,b,_root(K,k,Z,U,a,b))]
    C=tuple(min(q,c) for a,b,c in blocks for _ in range(a,b))
    J=d*sum((K.primitive(u-c)-K.primitive(u)+k*z*c
             for z,u,c in zip(Z,U,C)),F(0))
    center=2*lam*((1-k)*h*K.l**2+2*J)
    err=lam*q*(k+K.M/K.m)*K.l*d
    return {"lo":max(F(0),center-err), "hi":center+err,
            "center":center, "error":err, "midpoints":Z, "profile":C}

if __name__=="__main__":
    r=bracket_w2([(0,0),("1/2","3/4"),(1,1)],"1/2","1/5")
    print("exact W2 squared interval:",r["lo"],r["hi"])
    print("float display only:",float(r["lo"]),float(r["hi"]))
