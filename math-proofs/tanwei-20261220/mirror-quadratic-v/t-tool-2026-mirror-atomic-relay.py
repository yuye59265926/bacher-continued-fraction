"""A244: rigorous squared ambient W2 for V-shaped mirror exchange.

Usage: solve_mirror([(0,0),("1/2","3/4"),(1,1)], "1/2",
                    [("2/3","39/5120"),(1,"197/1024")], 32).
Contamination atoms are (radius, actual probability mass), summing to 0<t<1.
They occur on the source A leg and the reflected target B leg, not both.
Underlying radial CDF has positive rational piecewise-constant density.
k=dot(outward rays) in (0,1). Arithmetic is exact, stdlib only.
When H=R-R(k*) is nondecreasing, the output is the exact rational cost.
Otherwise returns a rigorous enclosure using a finite isotonic solve.
The returned midpoint profile is discrete and not a continuous coupling.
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


def weighted_root(K,k,Z,U,W,a,b,upper):
    def g(c):
        return sum((W[i]*(k*Z[i]-K.inv(U[i]-c))
                    for i in range(a,b)),F(0))
    br=sorted({F(0),upper} | {U[i]-p for i in range(a,b)
              for p in K.mass[1:-1] if 0<U[i]-p<upper})
    lo,hi=0,len(br)-1
    gl,gh=g(br[lo]),g(br[hi])
    assert gl<=0<=gh
    while hi-lo>1:
        mid=(lo+hi)//2; gm=g(br[mid])
        if gm<0: lo,gl=mid,gm
        else: hi,gh=mid,gm
    return br[lo]-gl*(br[hi]-br[lo])/(gh-gl)

def _exact_monotone(K,k,h,eta):
    zz=sorted(set(K.x)|{x/k for x in K.x if x/k<=K.l}|{a for a,w in eta})
    def H(u): return K.value(u)-K.value(k*u)
    if any(H(b)<H(a) for a,b in zip(zz,zz[1:])):
        return None
    J=F(0)
    for a,b in zip(zz,zz[1:]):
        e=sum((w for x,w in eta if x<=a),F(0))
        ca,cb=e+H(a),e+H(b)
        br=[a,b]
        if ca<h<cb: br.insert(1,a+(b-a)*(h-ca)/(cb-ca))
        for x,y in zip(br,br[1:]):
            def XX(u): return K.value(u)+e-min(h,e+H(u))
            X,Y=XX(x),XX(y)
            assert 0<=X<=Y<=1
            sub=[x]+[x+(y-x)*(p-X)/(Y-X) for p in K.mass[1:-1] if X<p<Y]+[y]
            def val(u):
                return (K.primitive(XX(u))-K.primitive(K.value(u))+
                        k*u*(min(h,e+H(u))-e))
            J+=sum(((r-l)*(val(l)+4*val((l+r)/2)+val(r))/6
                    for l,r in zip(sub,sub[1:])),F(0))
    return J

def solve_mirror(knots,k,contamination,cells=32):
    K=RadialCDF(knots); k=rational(k)
    if not 0<k<1: raise ValueError("k must be strictly between 0 and 1")
    if isinstance(cells,bool) or not isinstance(cells,int) or cells<1:
        raise ValueError("cells must be a positive integer")
    aa=tuple((rational(a),rational(w)) for a,w in contamination)
    if any(not(0<=a<=K.l and w>0) for a,w in aa):
        raise ValueError("atoms must have positive weight and radius in [0,L]")
    t=sum((w for a,w in aa),F(0))
    if not 0<t<1: raise ValueError("actual contamination total must be in (0,1)")
    lam=(1-t)/2; h=t/lam
    eta=tuple((a,w/lam) for a,w in aa)
    base=(1-k)*sum((a*a*w for a,w in eta),F(0))
    edges=sorted({i*K.l/cells for i in range(cells+1)} | {a for a,w in eta})
    W=tuple(b-a for a,b in zip(edges,edges[1:]))
    Z=tuple((a+b)/2 for a,b in zip(edges,edges[1:]))
    R=tuple(K.value(u) for u in Z)
    E=tuple(sum((w for a,w in eta if a<=u),F(0)) for u in Z)
    U=tuple(r+e for r,e in zip(R,E))
    blocks=[]
    for i in range(len(Z)):
        blocks.append((i,i+1,U[i]-K.value(k*Z[i])))
        while len(blocks)>1 and blocks[-2][2]>blocks[-1][2]:
            a,_,_=blocks[-2];_,b,_=blocks[-1]
            blocks[-2:]=[(a,b,weighted_root(K,k,Z,U,W,a,b,h+1))]
    C=tuple(min(h,c) for a,b,c in blocks for j in range(a,b))
    J=sum((d*(K.primitive(u-c)-K.primitive(r)+k*z*(c-e))
           for d,z,u,c,r,e in zip(W,Z,U,C,R,E)),F(0))
    center=2*lam*(base+2*J)
    err=lam*h*(k+K.M/K.m)*sum((d*d for d in W),F(0))
    lo=max(F(0),center-err);hi=center+err
    exactJ=_exact_monotone(K,k,h,eta)
    if exactJ is not None:
        exact=2*lam*(base+2*exactJ)
        assert lo<=exact<=hi
        lo=hi=exact
    return {"lo":lo,"hi":hi,"exact":exactJ is not None,"midpoint_estimate":center,
            "quadrature_halfwidth":err,"edges":tuple(edges),"midpoints":Z,"profile":C}

if __name__=="__main__":
    r=solve_mirror([(0,0),("1/2","3/4"),(1,1)],"1/2",
                   [("2/3","39/5120"),(1,"197/1024")])
    print("Exact rational enclosure of W2 squared:",r["lo"],r["hi"])
