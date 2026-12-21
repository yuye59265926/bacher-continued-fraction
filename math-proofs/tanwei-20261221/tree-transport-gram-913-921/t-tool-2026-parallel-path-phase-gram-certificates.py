"""Exact phase feasibility for a two-terminal fan of parallel simple paths.

Path (internal_diagonal, edge_magnitudes) lists internal vertices in order.
There can be at most one direct edge. Interiors belonging to separate paths
are disjoint. A locked phase is given in the convention of the post-Schur
offdiagonal as a rational (cos,sin) pair of unit length.
Free phases range over the full complex circle. Real-only free signs are
outside scope. All arithmetic used for decisions is exact Fraction.
"""
from fractions import Fraction as F

def unit(z):
    x,y=map(F,z)
    if x*x+y*y!=1: raise ValueError("expected a rational unit pair")
    return x,y

def continuant(d,w):
    p,q=F(0),F(1)
    for i,x in enumerate(d):
        p,q=q,q*x-(w[i-1]**2*p if i else 0)
    return q

def positive_det(d,w):
    p,q=F(0),F(1)
    for i,x in enumerate(d):
        p,q=q,q*x-(w[i-1]**2*p if i else 0)
        if q<=0:return None
    return q

def path_terms(d,w,shift):
    """Returns (left load,right load,amplitude), or None if internal not PD."""
    if len(d)+1!=len(w) or any(a<=0 for a in w): raise ValueError("invalid path")
    if not d:return F(0),F(0),w[0]
    d=tuple(x-shift for x in d)
    b=w[1:-1]
    z=positive_det(d,b)
    if z is None:return None
    A=w[0]**2*continuant(d[1:],b[1:])/z
    B=w[-1]**2*continuant(d[:-1],b[:-1])/z
    c=F(1)/z
    for a in w:c*=a
    return A,B,c

def annulus(lengths):
    """Closed interval of lengths of sums of freely rotating vectors."""
    a=tuple(map(F,lengths))
    if any(c<0 for c in a):raise ValueError("negative magnitude")
    s=sum(a,F(0))
    return (max(F(0),2*max(a,default=F(0))-s),s)

def sqrt_distance_at_most(u,c,v):
    """Exact |sqrt(u)-c| <= sqrt(v) for nonnegative u,c,v."""
    if min(u,c,v)<0:raise ValueError("nonnegative args")
    a=u+c*c-v
    return a<=0 or a*a<=4*c*c*u

def intersection(u,lo,hi,v):
    """Intersects the shifted horizontal annulus with a disk of radius sqrt(v)."""
    if min(u,lo,hi,v)<0 or lo>hi:raise ValueError("bad annulus")
    if lo*lo<=u<=hi*hi:return True
    return sqrt_distance_at_most(u,lo if u<lo*lo else hi,v)

def sqrt_sum_at_least(u,c,v):
    """Exact sqrt(u)+c >= sqrt(v) for nonnegative u,c,v."""
    h=v-u-c*c
    return h<=0 or h*h<=4*c*c*u

def min_norm_at_least(u,lo,hi,v):
    if v==0:return True
    if lo*lo<=u<=hi*hi:return False
    c=lo if u<lo*lo else hi
    a=u+c*c-v
    return a>=0 and a*a>=4*c*c*u

class Fan:
    def __init__(self,end_diagonal,paths):
        self.d0,self.d1=map(F,end_diagonal)
        self.paths=tuple((tuple(map(F,d)),tuple(map(F,w))) for d,w in paths)
        if not self.paths or sum(not d for d,w in self.paths)>1:
            raise ValueError("need >=1 path and <=1 direct edge")
        if any(len(d)+1!=len(w) or any(a<=0 for a in w) for d,w in self.paths):
            raise ValueError("invalid positive magnitudes")
        self.internals=sum(len(d) for d,w in self.paths)

    def condense(self,shift=0):
        h=F(shift)
        A=self.d0-h;B=self.d1-h; C=[]
        for d,w in self.paths:
            out=path_terms(d,w,h)
            if out is None:return None
            a,b,c=out
            A-=a;B-=b;C.append(c)
        return A,B,tuple(C)

    def certificate(self,locked=None,shift=0):
        locked={i:unit(z) for i,z in (locked or {}).items()}
        if any(i not in range(len(self.paths)) for i in locked):
            raise ValueError("bad index")
        D=self.condense(shift)
        if D is None:return dict(ok=False,reason="non-PD interior")
        A,B,C=D
        if min(A,B)<0:return dict(ok=False,reason="negative terminal residual",D=D)
        x=sum((C[i]*ux for i,(ux,uy) in locked.items()),F(0))
        y=sum((C[i]*uy for i,(ux,uy) in locked.items()),F(0))
        r2=x*x+y*y
        l,h=annulus(C[i] for i in range(len(C)) if i not in locked)
        v=A*B
        ok=intersection(r2,l,h,v)
        ranks=[]
        if ok:
            if A+B==0:ranks=[self.internals]
            else:
                if sqrt_sum_at_least(r2,h,v):ranks.append(self.internals+1)
                if not min_norm_at_least(r2,l,h,v):ranks.append(self.internals+2)
        return dict(ok=ok,D=D,locked_norm_sq=r2,free_annulus=(l,h),
                    capacity_sq=v,ranks=tuple(ranks))

    def pair_cos_window(self,i,j,shift=0):
        """Exact cos interval for relative phase of paths i,j, others free.
        Endpoints can include sqrt(capacity_sq); expressions are evaluated
        by contains_cos without rounding. None means infeasible even with
        all phases free.
        """
        if i==j or min(i,j)<0 or max(i,j)>=len(self.paths):raise ValueError("bad pair")
        D=self.condense(shift)
        if D is None:return None
        A,B,C=D
        if min(A,B)<0:return None
        l,h=annulus(c for k,c in enumerate(C) if k not in {i,j})
        pairlo,pairhi=abs(C[i]-C[j]),C[i]+C[j]
        # Disjoint [pairlo,pairhi] and [max(0,l-sqrt(v)),h+sqrt(v)].
        v=A*B
        if (pairhi<l and (l-pairhi)**2>v) or (pairlo>h and (pairlo-h)**2>v):
            return None
        return dict(p=C[i],q=C[j],lo_rad=l,hi_rad=h,cap_sq=v)

    @staticmethod
    def contains_cos(W,c):
        """Decision for a rational test cosine using the exact interval certificate."""
        c=F(c)
        if W is None or not -1<=c<=1:return False
        u=W['p']**2+W['q']**2+2*W['p']*W['q']*c
        return intersection(u,W['lo_rad'],W['hi_rad'],W['cap_sq'])

    def spectral_bracket(self,locked=None,steps=40):
        """Rational bracket on the best minimum eigenvalue over free phases."""
        if steps<0:raise ValueError("negative step count")
        lower=[self.d0-sum(w[0] for d,w in self.paths),
               self.d1-sum(w[-1] for d,w in self.paths)]
        upper=[self.d0,self.d1]
        for d,w in self.paths:
            for i,a in enumerate(d):
                lower.append(a-w[i]-w[i+1]);upper.append(a)
        lo,hi=min(lower)-1,min(upper)+1
        for _ in range(steps):
            x=(lo+hi)/2
            if self.certificate(locked,x)['ok']:lo=x
            else:hi=x
        return lo,hi
