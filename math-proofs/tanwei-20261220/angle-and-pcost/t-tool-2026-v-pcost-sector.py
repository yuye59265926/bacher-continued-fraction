"""A250. Certified NONQUADRATIC symmetric V-ray transport.

even_p_bracket(knots,p,k,atoms,cells,mass_grid) encloses actual ambient W_p^p.
p is an even integer >=2, and 0<k<1 with k>=1-2/p. The base radial CDF is a
positive rational histogram, equal on both legs. Atoms are (radius, ACTUAL
probability mass) in the mirrored contamination; their total lies in (0,1).
All exposed data exact rationals; discrete profile is an optimizer of the
finite surrogate, not a claimed physical transport.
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



def _good(p,k):
    if type(p) is not int or p<2 or p%2:raise ValueError("p must be an even integer >=2")
    if not 0<k<1:raise ValueError("outward cosine k must be in (0,1)")
    return k>=1-F(2,p)

def _leg_piece(K,p,u,E,c):
    if c==E:return F(0)
    a,b=(E,c) if E<c else (c,E)
    U=K.value(u)+E
    cut=[a]+sorted(U-y for y in K.mass[1:-1] if a<U-y<b)+[b]
    val=F(0)
    for x,y in zip(cut,cut[1:]):
        i=K._segment(K.mass,U-(x+y)/2)
        val+=K.density[i]*((u-K.inv(U-y))**p-(u-K.inv(U-x))**p)
    return val if E<c else -val

def even_p_bracket(knots,p,k,atoms,cells=18,mass_grid=32):
    k=rational(k)
    if not _good(p,k):raise ValueError("outside the sharp common-radius sector")
    if any(type(n) is not int or n<=0 for n in (cells,mass_grid)):
        raise ValueError("positive integer radial and mass grids required")
    K=RadialCDF(knots)
    atoms=tuple((rational(x),rational(w)) for x,w in atoms)
    t=sum((w for x,w in atoms),F(0))
    if not 0<t<1 or any(not(0<=x<=K.l and w>0) for x,w in atoms):
        raise ValueError("actual pollution masses must be positive and total in (0,1)")
    lam=(1-t)/2;h=t/lam;a=(2*(1-k))**(p//2)/2
    edges=sorted(set(K.x)|{x for x,w in atoms}|{K.l*i/cells for i in range(cells+1)})
    mid=tuple((x+y)/2 for x,y in zip(edges,edges[1:]))
    width=tuple(y-x for x,y in zip(edges,edges[1:]))
    cuts=tuple(h*i/mass_grid for i in range(mass_grid+1))
    vals=[F(0)]*len(cuts);all_pred=[]
    for u,d in zip(mid,width):
        E=sum((w/lam for x,w in atoms if x<=u),F(0))
        best=F(0);jbest=0;new=[];pred=[]
        for j,c in enumerate(cuts):
            if vals[j]<best or j==0:best=vals[j];jbest=j
            new.append(best+d*(_leg_piece(K,p,u,E,c)-p*a*u**(p-1)*c))
            pred.append(jbest)
        vals=new;all_pred.append(pred)
    ix=min(range(len(cuts)),key=vals.__getitem__)
    D=h*a*K.l**p+vals[ix]
    prof=[]
    for pred in reversed(all_pred):
        prof.append(cuts[ix]);ix=pred[ix]
    B=K.l+h/K.m
    K_u=h*p*(p-1)*(B**(p-2)*(1+K.M/K.m)+a*K.l**(p-2))
    K_c=p*(B**(p-1)+a*K.l**(p-1))
    rad=K_u*sum((d*d for d in width),F(0))/4
    mass=K_c*K.l*h/mass_grid
    upper_direct=a*sum((x**p*w/lam for x,w in atoms),F(0))
    return {"lo":2*lam*max(F(0),D-rad-mass),
            "hi":2*lam*min(upper_direct,D+rad),
            "finite_grid_objective":D,"scaled_radial_error":rad,
            "scaled_mass_error":mass,"midpoints":mid,"grid_profile":tuple(reversed(prof))}

def swapped_atom_gap(p,k,t,u,v):
    """Positive value certifies no optimal plan has all A->B mass diagonal.
    Base can be any atomless common radial distribution covering u and v."""
    k,t,u,v=map(rational,(k,t,u,v))
    _good(p,k)
    if not(0<t<1 and 0<u<v):raise ValueError("require 0<t<1, 0<u<v")
    c=lambda x,y:(x*x+y*y-2*k*x*y)**(p//2)
    lam=(1-t)/2
    return t*(c(u,u)+c(v,v))/2-lam*max(c(u,u),c(v,v))-t*c(u,v)
