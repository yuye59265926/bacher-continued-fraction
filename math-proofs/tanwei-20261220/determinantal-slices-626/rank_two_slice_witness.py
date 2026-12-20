"""Exact lower certificates for flat slices versus determinantal laws.
No third-party dependencies. A rank-two frame has two columns; entries are
rational or (real,imaginary) pairs of rationals. All outputs are exact.
"""
from fractions import Fraction as F
from itertools import combinations

class C:
    __slots__=("a","b")
    def __init__(self,x=0):
        if isinstance(x,C):self.a,self.b=x.a,x.b
        elif isinstance(x,(tuple,list)):self.a,self.b=map(F,x)
        else:self.a,self.b=F(x),F(0)
    def __bool__(self):return bool(self.a or self.b)
    def __add__(self,y):
        y=C(y);return C((self.a+y.a,self.b+y.b))
    __radd__=__add__
    def __neg__(self):return C((-self.a,-self.b))
    def __sub__(self,y):return self+(-C(y))
    def __mul__(self,y):
        y=C(y);return C((self.a*y.a-self.b*y.b,self.a*y.b+self.b*y.a))
    def divreal(self,r):return C((self.a/r,self.b/r))
    def conj(self):return C((self.a,-self.b))
    def norm_square(self):return self.a*self.a+self.b*self.b

def slice_gap(n,k,real=False):
    """Lower TV bound between uniform k-subsets of n and arbitrary DPPs."""
    if not isinstance(n,int) or not isinstance(k,int) or n<0 or not 0<=k<=n:
        raise ValueError("invalid slice")
    k=min(k,n-k)
    if k<2:return F(0)
    d=2 if real else 3
    return max(F(0),F(1,2*d)-F(1,2*(n-k+1)))

def partition_affinity_square(blocks,real=False):
    """Upper bound on squared Hellinger affinity: product(1-c_i^2).
    The TV lower bound is one minus the square root of the return value.
    """
    q=F(1)
    for n,k in blocks:
        c=slice_gap(n,k,real)
        q*=1-c*c
    return q

def rank_two_witness(frame,real=False,row_scale_square=None):
    """Return exact pair witness and audited expectations for a rank-two frame.
    The supplied frame spans the projector (columns need not be orthogonal).
    Optional rational row_scale_square absorbs square-root row normalizations.
    Zero rows have zero projection mass; fill their witness directions arbitrarily.
    """
    X=tuple(tuple(map(C,row)) for row in frame)
    n=len(X)
    if n<2 or any(len(row)!=2 for row in X):
        raise ValueError("expected an n by 2 frame")
    if real and any(x.b for row in X for x in row):
        raise ValueError("real witnesses require a real frame in this interface")
    s=(F(1),)*n if row_scale_square is None else tuple(map(F,row_scale_square))
    if len(s)!=n or any(v<0 for v in s):raise ValueError("bad row scale squares")
    a=sum(w*row[0].norm_square() for w,row in zip(s,X))
    d=sum(w*row[1].norm_square() for w,row in zip(s,X))
    b=sum(C(w)*x.conj()*y for w,(x,y) in zip(s,X))
    if not b:b=C(0)
    D=a*d-b.norm_square()
    if D<=0:raise ValueError("rank less than two")
    G=((C(d/D),(-b).divreal(D)),((-b.conj()).divreal(D),C(a/D)))
    def K(x,y):
        return sum(x[i]*G[i][j]*y[j].conj() for i in range(2) for j in range(2))
    w=[s[i]*K(x,x).a for i,x in enumerate(X)]
    Y=[x if w[i] else (C(1),C(0)) for i,x in enumerate(X)]
    wy=[K(y,y).a for y in Y]
    witness={}; probs={}; U=F(2,n*(n-1))
    for i,j in combinations(range(n),2):
        f=K(Y[i],Y[j]).norm_square()/(wy[i]*wy[j])
        p=w[i]*w[j]-s[i]*s[j]*K(X[i],X[j]).norm_square()
        assert 0<=f<=1 and p>=0
        witness[i,j]=f;probs[i,j]=p
    assert sum(probs.values())==1
    Ep=sum(probs[ij]*f for ij,f in witness.items())
    Eu=U*sum(witness.values())
    return dict(expectation_projection=Ep,expectation_uniform=Eu,
                actual_tv=sum(abs(p-U) for p in probs.values())/2,
                witness=witness,probabilities=probs)
