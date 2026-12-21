"""A262: Monge-grid endpoint certification and exact counterexample extraction.

Matrix rows and columns must already be in the requested physical order.
Inputs: rational strings, ints, or Fraction. Marginals are dense mass vectors.
Exact Python stdlib only. Positive mixed increments admit a linear-size test.
"""
from dataclasses import dataclass
from fractions import Fraction as F


def _matrix(cost):
    c=tuple(tuple(map(F,row)) for row in cost)
    if not c or not c[0] or any(len(row)!=len(c[0]) for row in c):
        raise ValueError("nonempty rectangular cost matrix required")
    return c


def _mass(w,n):
    w=tuple(map(F,w))
    if len(w)!=n or any(v<0 for v in w) or sum(w)!=1:
        raise ValueError("invalid dense probability vector")
    return w


def _mixed(c):
    return tuple(tuple(c[i+1][j]+c[i][j+1]-c[i][j]-c[i+1][j+1]
        for j in range(len(c[0])-1)) for i in range(len(c)-1))


def monge_increments(cost):
    return _mixed(_matrix(cost))


def cost_from_increments(d):
    """Recover canonical zero first row/column representative."""
    a=tuple(tuple(map(F,row)) for row in d)
    if not a or not a[0] or any(len(row)!=len(a[0]) for row in a):
        raise ValueError("nonempty rectangular increments required")
    c=[[F(0)]*(len(a[0])+1) for _ in range(len(a)+1)]
    for i,row in enumerate(a):
        for j,v in enumerate(row):
            c[i+1][j+1]=c[i+1][j]+c[i][j+1]-c[i][j]-v
    return tuple(map(tuple,c))


def _cells(alpha,beta):
    m=len(alpha)
    i=j=0
    a=alpha[0]
    b=beta[0]
    while i<m and j<m:
        z=min(a,b)
        if z:
            yield i,j,z
        a,b=a-z,b-z
        if not a:
            i+=1
            if i<m:
                a=alpha[i]
        if not b:
            j+=1
            if j<m:
                b=beta[j]


def _two_directional_source(m,i,k,w):
    a=[F(0)]*m
    b=[F(0)]*m
    a[i]+=w
    a[k+1]+=1-w
    b[i+1]+=w
    b[k]+=1-w
    return tuple(a),tuple(b)


def _score(c,a,b,j):
    return sum((w*(c[i][j]-c[k][j]) for i,k,w in _cells(a,b)),F(0))


@dataclass(frozen=True)
class Gap:
    rows: tuple
    increments: tuple
    source_alpha: tuple
    source_beta: tuple
    targets: tuple  # left, probe, right; entire integer interval also valid
    endpoint_value: F
    full_value: F

    @property
    def gap(self):
        return self.full_value-self.endpoint_value


@dataclass(frozen=True)
class GridCheck:
    monge: bool
    endpoints: object  # True/False within Monge, None outside it
    negative_increment: object = None
    witness: object = None


def _gap(c,d,i,k,p,q):
    a,b=d[i][p],d[k][p]
    u,v=d[i][q],d[k][q]
    w=(b/(a+b)+v/(u+v))/2
    aa,bb=_two_directional_source(len(c),i,k,w)
    lo,probe,hi=p,p+1,q+1
    left=_score(c,aa,bb,lo)
    mid=_score(c,aa,bb,probe)
    right=_score(c,aa,bb,hi)
    assert mid>max(left,right)
    return Gap((i,k),(p,q),aa,bb,(lo,probe,hi),max(left,right),mid)


def analyze_grid(cost):
    """Exact classification of universal endpoint replacement for Monge grids.

    A negative certificate returns exact extrema on its target triple AND on
    the full target index interval from left to right.
    """
    c=_matrix(cost)
    d=_mixed(c)
    for i,row in enumerate(d):
        for j,v in enumerate(row):
            if v<0:
                return GridCheck(False,None,(i,j))
    if len(d)<2 or len(d[0])<2:
        return GridCheck(True,True)
    if all(v>0 for row in d for v in row):
        for i in range(len(d)-1):
            for p in range(len(d[0])-1):
                if d[i][p]*d[i+1][p+1]>d[i][p+1]*d[i+1][p]:
                    return GridCheck(True,False,witness=_gap(c,d,i,i+1,p,p+1))
    else:
        def descend_pairs(a,b):
            prev=None
            for q,(x,y) in enumerate(zip(a,b)):
                if x+y:
                    if prev is not None and a[prev]*y>x*b[prev]:
                        return prev,q
                    prev=q
            return None
        if len(d)<=len(d[0]):
            for i in range(len(d)):
                for k in range(i+1,len(d)):
                    v=descend_pairs(d[i],d[k])
                    if v is not None:
                        return GridCheck(True,False,witness=_gap(c,d,i,k,*v))
        else:
            cols=tuple(zip(*d))
            for p in range(len(cols)):
                for q in range(p+1,len(cols)):
                    v=descend_pairs(cols[p],cols[q])
                    if v is not None:
                        i,k=v
                        signs=descend_pairs(d[i],d[k])
                        assert signs is not None
                        return GridCheck(True,False,witness=_gap(c,d,i,k,*signs))
    return GridCheck(True,True)


def _is_monge(c):
    return all(v>=0 for row in _mixed(c) for v in row)


def _targets(allowed,n):
    ks=tuple(range(n)) if allowed is None else tuple(sorted(set(allowed)))
    if not ks or any(not isinstance(k,int) or not 0<=k<n for k in ks):
        raise ValueError("invalid allowed target indices")
    return ks


def endpoint_optimum(cost,alpha,beta,allowed=None):
    """Exact best if restricted to the extreme allowed columns.

    Does not assume or certify equality with unrestricted allowed targets.
    """
    c=_matrix(cost)
    if not _is_monge(c):
        raise ValueError("non-Monge cost")
    a,b=_mass(alpha,len(c)),_mass(beta,len(c))
    ks=_targets(allowed,len(c[0]))
    lo,hi=ks[0],ks[-1]
    cur=_score(c,a,b,hi)
    best,best_t,t=cur,F(0),F(0)
    for i,k,w in _cells(a,b):
        t+=w
        cur+=w*(c[i][lo]-c[k][lo]-c[i][hi]+c[k][hi])
        if cur>best:
            best,best_t=cur,t
    return best,best_t


def actual_worst(cost,alpha,beta,allowed=None):
    """Exact full allowed-set optimizer by ordinary finite monotone-chain DP.

    Returns (value,dense target marginal). Works on all Monge matrices, not
    necessarily endpoint-certified. Includes sorting/checks on entry.
    """
    c=_matrix(cost)
    if not _is_monge(c):
        raise ValueError("non-Monge cost")
    a,b=_mass(alpha,len(c)),_mass(beta,len(c))
    ks=_targets(allowed,len(c[0]))
    cells=tuple(_cells(a,b))
    i,k,w=cells[0]
    old=[w*(c[i][j]-c[k][j]) for j in ks]
    parents=[]
    for i,k,w in cells[1:]:
        p=0
        row=[]
        new=[]
        for t,j in enumerate(ks):
            if old[t]>old[p]:
                p=t
            new.append(old[p]+w*(c[i][j]-c[k][j]))
            row.append(p)
        old=new
        parents.append(row)
    t=max(range(len(ks)),key=old.__getitem__)
    ans=old[t]
    mu=[F(0)]*len(c[0])
    for r in range(len(cells)-1,-1,-1):
        mu[ks[t]]+=cells[r][2]
        if r:
            t=parents[r-1][t]
    return ans,tuple(mu)
