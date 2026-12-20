"""Certificates for the two-token grid obstruction for even convex costs.

Use rational s,t and an exact oracle h(x) returning int/Fraction at
rational x>=0, with h(0)=0 after normalization. Convexity, even extension
and finiteness are mathematical preconditions, not tested by the tool.

The 3D construction uses uniform mass on four signed parity sites and
the four associated Dirac readouts. Three coordinate anchors give a
rigorous lower bound for any two-label empirical law at free positions.
No external numerical optimizer or data.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product


def _eval(h,x):
    y=h(abs(F(x)))
    if not isinstance(y,(int,F)):
        raise ValueError("the cost oracle must return exact int/Fraction")
    return F(y)


def parity_cube(s):
    s=F(s)
    if s<=0:
        raise ValueError("s must be positive")
    dirs=tuple(v for v in product((-1,1),repeat=3) if v[0]*v[1]*v[2]==1)
    X=tuple(tuple(s*i for i in v) for v in dirs)
    return X,dirs


def parity_costs(h,s,t):
    s,t=F(s),F(t)
    if s<=0 or _eval(h,0)!=0:
        raise ValueError("need s>0 and h(0)=0")
    f=_eval(h,3*s-t)+3*_eval(h,s+t)
    b=(_eval(h,3*s-t)+_eval(h,3*s+t)
       +3*_eval(h,s-t)+3*_eval(h,s+t))/2
    return f,b


def find_probe(h,height=10):
    """Finite rational search. None does NOT prove the cost is quadratic."""
    if int(height)!=height or height<1:
        raise ValueError("positive integer search height is required")
    P=sorted({F(a,b) for a in range(1,int(height)+1)
             for b in range(1,int(height)+1)})
    for s in P:
        for t in P:
            a,b=parity_costs(h,s,t)
            if a!=b:
                return s,t if b>a else -t
    return None


@dataclass(frozen=True)
class Certificate:
    s: F
    t: F
    S: F
    reference: F
    exact_cube: F
    free_grid_lower: F
    error_cut: F | None = None

    @property
    def gap(self):
        return self.free_grid_lower-self.reference

    def observations(self):
        d=3
        _,rows=parity_cube(self.s)
        anchors=tuple((tuple(self.S if j==i else F(0) for j in range(d)),
                       (-self.S*self.s,self.S*self.s)) for i in range(d))
        return anchors+tuple((v,(self.t,self.t)) for v in rows)


def convex_certificate(h,s,t):
    """Exact continuity-based certificate; reflect t automatically if needed."""
    s,t=F(s),F(t)
    a,b=parity_costs(h,s,t)
    if a>b:
        t=-t
        a,b=parity_costs(h,s,t)
    if not b>a:
        raise ValueError("the given (s,t) does not distinguish the parity cost")
    R=3*s+abs(t)+1
    L=_eval(h,R+1)-_eval(h,R)
    if L<=0:
        raise ValueError("incompatible convex oracle")
    e=min(s/2,F(1,3),(b-a)/(48*L))
    S=F(1)
    while _eval(h,S*e)/2<a+(b-a)/2:
        S*=2
    Q=min(_eval(h,S*e)/2,b-12*L*e)
    return Certificate(s,t,S,a,b,Q,e)


def power_anchor_certificate(p,S,beta=None):
    """Smaller rational certificate for integer powers, p!=2.

    For p>1 choose rational beta>0 with 4*3**(p-1)/S**p <= beta**(p-1).
    This inequality certifies the weighted Holder transfer without radicals.
    """
    if int(p)!=p or p<1 or p==2 or not S>0:
        raise ValueError("need an integer p>=1, p!=2, and positive anchor scale")
    p=int(p)
    S=F(S)
    t=F(-1,2) if p<2 else F(1,2)
    a,b=parity_costs(lambda x:x**p,F(1,2),t)
    Lp=4*3**(p-1)
    if p==1:
        low=b*min(1,S/Lp)
    else:
        beta=F(beta)
        if beta<=0 or Lp/S**p>beta**(p-1):
            raise ValueError("beta does not certify the stated Holder bound")
        low=b/(1+beta)**(p-1)
    return Certificate(F(1,2),t,S,a,b,low)


if __name__=="__main__":
    print(power_anchor_certificate(1,12))
    print(power_anchor_certificate(3,10,F(1,5)))
