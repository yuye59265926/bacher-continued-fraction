"""Exact four-minor certificates for bipartite graph-subspace quota DPPs.
Scalars are int/Fraction or pairs (a,b) encoding a+b*z, z^2=z-1.
No third-party packages. A graph frame is the vertical stack of T and I.
Vertices in an output certificate use zero-based row/column indices of T.
"""
from fractions import Fraction as F
from itertools import combinations

class Q:
    """Arithmetic in Q[z]/(z*z-z+1)."""
    __slots__=("a","b")
    def __init__(self,x=0):
        if isinstance(x,Q):self.a,self.b=x.a,x.b
        elif isinstance(x,(tuple,list)):self.a,self.b=map(F,x)
        else:self.a,self.b=F(x),F(0)
    def __bool__(self):return bool(self.a or self.b)
    def __eq__(self,x):
        x=Q(x);return self.a==x.a and self.b==x.b
    def __add__(self,x):
        x=Q(x);return Q((self.a+x.a,self.b+x.b))
    __radd__=__add__
    def __neg__(self):return Q((-self.a,-self.b))
    def __sub__(self,x):return self+(-Q(x))
    def __mul__(self,x):
        x=Q(x)
        return Q((self.a*x.a-self.b*x.b,self.a*x.b+self.b*x.a+self.b*x.b))
    __rmul__=__mul__
    def conj(self):return Q((self.a+self.b,-self.b))
    def norm(self):return self.a*self.a+self.a*self.b+self.b*self.b
    def __truediv__(self,x):
        x=Q(x);y=self*x.conj();n=x.norm()
        return Q((y.a/n,y.b/n))
    def __repr__(self):return f"Q(({self.a!s}, {self.b!s}))"

def matrix(T):
    T=tuple(tuple(map(Q,row)) for row in T)
    if not T or not T[0] or any(len(row)!=len(T[0]) for row in T):
        raise ValueError("expected a nonempty rectangular matrix")
    return T

def _profile(T,limit=None):
    X=[list(row) for row in T]
    nr,nc=len(X),len(X[0])
    rr,cc=list(range(nr)),list(range(nc))
    count=0
    for k in range(min(nr,nc) if limit is None else min(limit,nr,nc)):
        ij=next(((i,j) for i in range(k,nr) for j in range(k,nc) if X[i][j]),None)
        if ij is None:break
        i,j=ij
        X[i],X[k]=X[k],X[i];rr[i],rr[k]=rr[k],rr[i]
        if j!=k:
            for row in X:row[j],row[k]=row[k],row[j]
            cc[j],cc[k]=cc[k],cc[j]
        p=X[k][k]
        for i in range(k+1,nr):
            if X[i][k]:
                t=X[i][k]/p
                for j in range(k+1,nc):X[i][j]=X[i][j]-t*X[k][j]
        count+=1
    return tuple(rr[:count]),tuple(cc[:count])

def determinant(T):
    """Exact square determinant. Empty determinant is one."""
    X=[list(map(Q,row)) for row in T]; n=len(X); out=Q(1)
    if any(len(row)!=n for row in X):raise ValueError("expected square")
    for k in range(n):
        i=next((i for i in range(k,n) if X[i][k]),None)
        if i is None:return Q()
        if i!=k:X[i],X[k]=X[k],X[i];out=-out
        p=X[k][k];out=out*p
        for i in range(k+1,n):
            if X[i][k]:
                t=X[i][k]/p
                for j in range(k+1,n):X[i][j]=X[i][j]-t*X[k][j]
    return out

def _weight(T,I,J):
    return determinant([[T[i][j] for j in J] for i in I]).norm()

def witness(T,m):
    """Return four minor-norms cutting independence, or None iff independent.
    Raises ValueError for a zero-mass quota. Interior rank cases inspect only a
    pivot square of size <=m+3 by the theorem. Boundary cases use generic scan.
    """
    T=matrix(T)
    if not isinstance(m,int) or m<0:
        raise ValueError("quota must be a nonnegative integer")
    rr,cc=_profile(T, m+3)
    r=len(rr)
    if m>r:raise ValueError("zero mass quota")
    if m==0 or m==r:return None
    I0,J0=tuple(sorted(rr[:m])),tuple(sorted(cc[:m]))
    q00=_weight(T,I0,J0)
    assert q00>0
    rs,cs=tuple(range(len(T))),tuple(range(len(T[0])))
    real=all(not z.b for row in T for z in row)
    local = m>=2 and (r>=m+3 or (r==m+2 and (m>=3 or real)))
    if local:rs,cs=tuple(sorted(rr)),tuple(sorted(cc))
    def scan(rs,cs):
        ni=[(I,_weight(T,I,J0)) for I in combinations(rs,m)]
        nj=[(J,_weight(T,I0,J)) for J in combinations(cs,m)]
        for I,q10 in ni:
            if I==I0:continue
            for J,q01 in nj:
                if J==J0:continue
                q11=_weight(T,I,J)
                if q00*q11!=q01*q10:
                    return dict(rows=(I0,I),columns=(J0,J),weights=(q00,q01,q10,q11))
        return None
    if r==4 and m==2 and not real:
        # At most one extra row or column can be needed for a rank-four core.
        br,bc=tuple(sorted(rr)),tuple(sorted(cc))
        out=scan(br,bc)
        if out:return out
        for i in rs:
            if i not in br:
                out=scan(tuple(sorted(br+(i,))),bc)
                if out:return out
        for j in cs:
            if j not in bc:
                out=scan(br,tuple(sorted(bc+(j,))))
                if out:return out
        return None
    out=scan(rs,cs)
    if local and out is None:raise AssertionError("interior obstruction theorem")
    return out
