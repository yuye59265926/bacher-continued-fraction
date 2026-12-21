"""A344: sharp near-dense uniform-marginal coupling spectra.

optimal returns the normalized doubly stochastic matrix M=mP, not joint P.
Quad represents exact a+b*sqrt(D); no third-party dependencies.
"""
from fractions import Fraction as F
from math import isqrt


class Quad:
    __slots__=("a","b","D")
    def __init__(self,a=0,b=0,D=0):
        a,b=F(a),F(b)
        if not isinstance(D,int) or D<0:
            raise ValueError("radicand must be a nonnegative integer")
        u=isqrt(D)
        if u*u==D:
            a+=u*b
            b=F(0)
        self.a,self.b,self.D=a,b,D
    def _cast(self,x):
        if isinstance(x,Quad):
            if x.D!=self.D:
                if x.b:
                    raise ValueError("different quadratic fields")
                return Quad(x.a,0,self.D)
            return x
        return Quad(x,0,self.D)
    def __add__(self,x):
        x=self._cast(x)
        return Quad(self.a+x.a,self.b+x.b,self.D)
    __radd__=__add__
    def __neg__(self):
        return Quad(-self.a,-self.b,self.D)
    def __sub__(self,x):
        return self+(-self._cast(x))
    def __rsub__(self,x):
        return self._cast(x)+(-self)
    def __mul__(self,x):
        x=self._cast(x)
        return Quad(self.a*x.a+self.D*self.b*x.b,self.a*x.b+self.b*x.a,self.D)
    __rmul__=__mul__
    def __truediv__(self,x):
        x=self._cast(x)
        Z=x.a*x.a-x.D*x.b*x.b
        if not Z:
            raise ZeroDivisionError
        return self*Quad(x.a/Z,-x.b/Z,x.D)
    def __rtruediv__(self,x):
        return self._cast(x)/self
    def sign(self):
        p=(self.a>0)-(self.a<0)
        q=(self.b>0)-(self.b<0)
        if not p or not q or p==q:
            return p or q
        u=self.a*self.a-self.D*self.b*self.b
        return p*((u>0)-(u<0))
    def compare(self,x):
        if isinstance(x,Quad) and x.D!=self.D and x.b:
            L=self-x.a
            p=L.sign()
            q=(x.b>0)-(x.b<0)
            if p!=q:
                return (p>q)-(p<q)
            return p*(L*L-x.D*x.b*x.b).sign()
        return (self-x).sign()
    def __eq__(self,x):
        try:
            return not self.compare(x)
        except (TypeError,ValueError):
            return False
    def __lt__(self,x):
        return self.compare(x)<0
    def __le__(self,x):
        return self.compare(x)<=0
    def __gt__(self,x):
        return self.compare(x)>0
    def __ge__(self,x):
        return self.compare(x)>=0
    def __bool__(self):
        return bool(self.a or self.b)
    def __repr__(self):
        return f"Quad({self.a},{self.b},{self.D})"
    def __float__(self):
        return float(self.a)+float(self.b)*(self.D**.5)


def high_x(m,s):
    if not isinstance(m,int) or not isinstance(s,int) or not (m>=16 and 1<=s<=m//3):
        raise ValueError("certified range is m>=16, 1<=s<=m//3")
    D=(m-2*s)*(m-s)
    return s/Quad(m*(s-1),1,D)


def entry_oracle(m,z):
    """Returns (optimal rho squared, M(i,j) evaluator), O(1) per cell."""
    if not isinstance(m,int) or not isinstance(z,int) or m<2 or z<0:
        raise ValueError("need integer dimensions")
    if z==0:
        return F(0),lambda i,j:F(1,m)
    if z<=m:
        aa=F(1,m-1)
        bb=F(m-1-z,(m-1)*(m-z)) if z<m else 0
        actual=m if z==m-1 else z
        return aa*aa,lambda i,j: (0 if i==j and i<actual
                                    else aa if min(i,j)<actual else bb)
    s=z-m
    x=high_x(m,s)
    r=m-2*s
    h=2*s*(1-(s-1)*x)/(m-s)
    y=(1-2*(s-1)*x)/r
    l=h/s
    k=l-x
    a=(1-h)/r
    w=(1-h)/(r-1)

    def cell(i,j):
        if i>j:
            i,j=j,i
        if i<s:
            if j>=2*s:
                return y
            return 0 if j%s==i else x
        if i<2*s:
            if j>=2*s:
                return a
            return l if i==j else k
        return 0 if i==j else w
    return 2*x*x,cell


def optimal(m,z):
    """Returns (optimal rho^2, exact normalized doubly stochastic M)."""
    rho,c=entry_oracle(m,z)
    return rho,tuple(tuple(c(i,j) for j in range(m)) for i in range(m))


def psd(A):
    """Exact pivoted-by-order PSD certificate, including zero pivot rules."""
    A=[list(row) for row in A]
    n=len(A)
    for i in range(n):
        p=A[i][i]
        if p<0:
            return False
        if not p:
            if any(A[i][j] for j in range(i+1,n)):
                return False
        else:
            for j in range(i+1,n):
                for k in range(j,n):
                    v=A[j][k]-A[i][j]*A[i][k]/p
                    A[j][k]=A[k][j]=v
    return True


def spectral_check(M,rho2):
    if not isinstance(rho2,Quad):
        rho2=F(rho2)
    m=len(M)
    if (m<2 or any(len(row)!=m or any(x<0 for x in row) or sum(row)!=1 for row in M)
            or any(sum(col)!=1 for col in zip(*M))):
        raise ValueError("expected exact doubly stochastic matrix")
    M=tuple(tuple(x if isinstance(x,Quad) else F(x) for x in row) for row in M)
    return psd([[(rho2 if i==j else 0)+(1-rho2)/m
                 -sum(x*y for x,y in zip(M[i],M[j]))
                 for j in range(m)] for i in range(m)])


def row_zero_lower_squared(m,r):
    """Lower bound for rho^2 from r zeros in one row or column."""
    if not 0<=r<m:
        raise ValueError("invalid zero count")
    return F(r,(m-1)*(m-r))


def equality_shape(M):
    """Zero count, degrees and connected components of the bipartite zero graph.
    Does not assert sufficient pattern feasibility for an exact optimum.
    """
    m=len(M)
    R=[tuple(j for j,x in enumerate(row) if x==0) for row in M]
    C=[tuple(i for i,T in enumerate(R) if j in T) for j in range(m)]
    C0={}
    seen=set()
    for i in range(m):
        if i in seen or not R[i]:
            continue
        A={i}
        q=[i]
        seen.add(i)
        edges=0
        while q:
            x=q.pop()
            T=tuple(m+j for j in R[x]) if x<m else C[x-m]
            edges+=len(T)
            for y in T:
                if y not in A:
                    q.append(y)
                    A.add(y)
                    seen.add(y)
        C0[edges//2]=C0.get(edges//2,0)+1
    return sum(map(len,R)),tuple(map(len,R)),tuple(map(len,C)),C0
