"""A245. Rational brackets for the mirrored V-ray angle crossover.

limiting_bracket(knots, atoms, gamma, cells): brackets the scaled crossover
energy V_gamma. finite_bracket(knots, atoms, k, t, cells): brackets actual W2^2.
Knots are (radius, CDF), strict positive piecewise constant radial density.
Atoms are (radius, probability) with total one (unlike A244's actual masses).
All data exact (Fraction/int/string); cells is a positive integer. Stdlib only.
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



def _problem(knots,atoms,cells):
    K=RadialCDF(knots)
    aa=tuple((rational(x),rational(w)) for x,w in atoms)
    if sum((w for x,w in aa),F(0))!=1 or any(not(0<=x<=K.l and w>0) for x,w in aa):
        raise ValueError("atoms must have positive masses summing to 1 and lie in [0,L]")
    if isinstance(cells,bool) or not isinstance(cells,int) or cells<=0:
        raise ValueError("cells must be a positive integer")
    return K,aa

def _limit(K,aa,g,cells):
    edge=tuple(sorted(set(K.x)|{x for x,w in aa}|{K.l*i/cells for i in range(cells+1)}))
    z=tuple((a+b)/2 for a,b in zip(edge,edge[1:]))
    d=tuple(b-a for a,b in zip(edge,edge[1:]))
    f=tuple(K.density[K._segment(K.x,u)] for u in z)
    Y=tuple(sum((w for x,w in aa if x<=u),F(0))+g*u*v for u,v in zip(z,f))
    W=tuple(a/v for a,v in zip(d,f))
    stack=[]
    for i,(w,y) in enumerate(zip(W,Y)):
        stack.append((i,i+1,w,w*y))
        while len(stack)>1:
            a,b,p,q=stack[-2]; _,c,r,s=stack[-1]
            if q*r<=s*p:break
            stack[-2:]=[(a,c,p+r,q+s)]
    C=tuple(min(F(1),s/w) for a,b,w,s in stack for j in range(a,b))
    # Offset after completing the weighted square, plus discrete minimum.
    m2=sum((w*x*x for x,w in aa),F(0))
    f2=sum((v*(b**3-a**3)/3 for a,b,v in zip(K.x,K.x[1:],K.density)),F(0))
    center=g*m2-g*g*f2+sum((w*(c-y)**2 for w,c,y in zip(W,C,Y)),F(0))
    variance=g*g*sum((v*a**3/12 for a,v in zip(d,f)),F(0))
    return {"lo":max(F(0),center),"hi":min(g*m2,center+variance),
            "variance":variance,"midpoints":z,"profile":C}

def limiting_bracket(knots,atoms,gamma,cells=32):
    K,aa=_problem(knots,atoms,cells);g=rational(gamma)
    if g<0:raise ValueError("gamma must be nonnegative")
    return _limit(K,aa,g,cells)

def finite_bracket(knots,atoms,k,t,cells=32):
    K,aa=_problem(knots,atoms,cells);k,t=rational(k),rational(t)
    if not(0<k<1 and 0<t<1):raise ValueError("require 0<k,t<1")
    lam=(1-t)/2;h=t/lam;g=(1-k)/h
    r=_limit(K,aa,g,cells)
    zones=sorted((K.inv(max(F(0),p-h)),K.inv(min(F(1),p+h)))
                 for p in K.mass[1:-1])
    total=F(0);end=F(0)
    for l,u in zones:
        total+=max(F(0),u-max(l,end));end=max(end,u)
    # Exact bound on the integral of the local difference quotient modulus.
    e=total*(1/K.m-1/K.M)*min(F(1),g*K.l*K.M)**2
    scale=2*lam*h*h
    return {"lo":scale*max(F(0),r["lo"]-e),
            "hi":scale*min(g*sum((w*x*x for x,w in aa),F(0)),r["hi"]+e),
            "crossover":r,"gamma":g,"scaled_taylor_error":e}

if __name__=="__main__":
    R=[(0,0),("1/2","3/4"),(1,1)]
    print(limiting_bracket(R,[(1,1)],1,32))
