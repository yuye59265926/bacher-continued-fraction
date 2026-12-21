"""A435: finite CN linear models and portable rational CAT(0) cut proofs.

Variables are squared distances. All rows have the form row dot Z >= 0.
Finite-level feasibility is NOT an embedding certificate. Verify a negative
cut with combine_cut plus evaluate/box_upper, without an LP package.
"""
from fractions import Fraction as F
from itertools import combinations


class Terms:
    """Original labels 0..n-1, then canonical unordered binary midpoint terms."""
    def __init__(self, n, parents=()):
        if type(n) is not int or n < 1:
            raise ValueError("at least one original label")
        self.n, self.parents, self.lookup = n, [], {}
        for pair in parents:
            j = len(self)
            if self.mid(*pair) != j:
                raise ValueError("parent list requires new nondegenerate terms")

    def __len__(self):
        return self.n+len(self.parents)

    def mid(self, a, b):
        if not all(type(z) is int and 0 <= z < len(self) for z in (a,b)):
            raise ValueError("parents must exist")
        if a == b:
            return a
        pair = min(a,b), max(a,b)
        if pair not in self.lookup:
            self.lookup[pair] = len(self)
            self.parents.append(pair)
        return self.lookup[pair]

    def parent_pair(self, m):
        if type(m) is not int or not self.n <= m < len(self):
            raise ValueError("not a midpoint term")
        return self.parents[m-self.n]


def level(n, depth, max_terms=4000):
    """All unordered distinct midpoint pairs, iterated for depth rounds."""
    if type(depth) is not int or depth < 0:
        raise ValueError("nonnegative integer depth")
    T = Terms(n)
    if max_terms is not None and len(T)>max_terms:
        raise ValueError("term limit exceeded")
    for _ in range(depth):
        old = len(T)
        if max_terms is not None and n+old*(old-1)//2 > max_terms:
            raise ValueError("term limit exceeded before next layer")
        for a,b in combinations(range(old),2):
            T.mid(a,b)
    return T


def _add(dst, src, weight=1):
    if not weight:
        return
    for k,v in src.items():
        y = dst.get(k,0)+weight*v
        if y:
            dst[k] = y
        else:
            dst.pop(k,None)


def _linear(T, triples):
    R = {}
    for a,b,c in triples:
        if not all(type(z) is int and 0<=z<len(T) for z in (a,b)):
            raise ValueError("unknown label")
        if a != b:
            _add(R,{(min(a,b),max(a,b)):c})
    return R


def row(T, spec):
    """Return an integer sparse universal row; sign convention >=0."""
    spec = tuple(spec)
    if len(spec)==3 and spec[0]=="nonneg":
        _,a,b = spec
        return _linear(T,[(a,b,1)])
    if len(spec)==3 and spec[0]=="cn":
        _,m,z = spec
        a,b = T.parent_pair(m)
        return _linear(T,[(z,a,2),(z,b,2),(a,b,-1),(z,m,-4)])
    if len(spec)==4 and spec[0]=="half":
        _,m,x,sign = spec
        a,b = T.parent_pair(m)
        if x not in (a,b) or sign not in (1,-1) or type(sign) is not int:
            raise ValueError("half row must use a parent endpoint and sign +/-1")
        return _linear(T,[(m,x,4*sign),(a,b,-sign)])
    raise ValueError("invalid proof row")


def specs(T):
    """Generate model constraints lazily (original distances are fixed elsewhere)."""
    for a,b in combinations(range(len(T)),2):
        yield "nonneg",a,b
    for m in range(T.n,len(T)):
        a,b = T.parent_pair(m)
        for x in (a,b):
            for sign in (1,-1):
                yield "half",m,x,sign
        for z in range(len(T)):
            yield "cn",m,z


def lp_rows(T):
    for spec in specs(T):
        yield spec, row(T,spec)


def _table(D, n):
    A = tuple(tuple(map(F, r)) for r in D)
    if len(A)!=n or any(len(r)!=n for r in A):
        raise ValueError("wrong matrix size")
    if any(A[i][i]!=0 for i in range(n)) or any(
        A[i][j]!=A[j][i] or A[i][j]<0 for i,j in combinations(range(n),2)):
        raise ValueError("symmetric nonnegative matrix with zero diagonal required")
    return A


def check_primal(T, D, original=None):
    """Exact checking of a claimed finite-stage primal array only."""
    A = _table(D,len(T))
    if original is not None and tuple(r[:T.n] for r in A[:T.n]) != _table(original,T.n):
        return {"status":"invalid", "reason":"original distances do not match"}
    for spec,R in lp_rows(T):
        v = sum(c*A[i][j] for (i,j),c in R.items())
        if v < 0:
            return {"status":"invalid", "row":spec, "gap":v}
    return {"status":"feasible_relaxation", "terms":len(T)}


def combine(T, proof):
    """Each proof element is (nonnegative rational multiplier, atom spec)."""
    R = {}
    for weight,spec in proof:
        w = F(weight)
        if w<0:
            raise ValueError("certificate multipliers must be nonnegative")
        _add(R,row(T,spec),w)
    return R


def combine_cut(T, proof):
    """Portable universal cut on original labels, requiring exact elimination."""
    R = combine(T,proof)
    if any(j >= T.n for i,j in R):
        raise ValueError("some auxiliary distance failed to cancel")
    return R


def evaluate(R, D):
    A = _table(D,len(D))
    return sum((c*A[i][j] for (i,j),c in R.items()),F(0))


def box_upper(R, lower, upper):
    L,U = _table(lower,len(lower)),_table(upper,len(lower))
    if any(L[i][j] > U[i][j] for i,j in combinations(range(len(L)),2)):
        raise ValueError("empty input box")
    return sum((c*(U if c>0 else L)[i][j] for (i,j),c in R.items()),F(0))


def distortion_floor(R, D):
    """One certified lower bound on the optimum squared distortion."""
    A = _table(D,len(D))
    positive = sum((c*A[i][j] for (i,j),c in R.items() if c>0),F(0))
    negative = sum((c*A[i][j] for (i,j),c in R.items() if c<0),F(0))
    if positive <= 0:
        if negative: raise ValueError("require a strictly positive table for a nontrivial cut")
        return F(1)
    return max(F(1),-negative/positive)


def _dyadic(t):
    t = F(t)
    d = t.denominator
    if not 0<=t<=1 or d & (d-1):
        raise ValueError("dyadic t in [0,1] required")
    return t


def _pack(W):
    return tuple((v,k) for k,v in sorted(W.items()))


def dyadic_trace(T,a,b,z,t):
    """Build O(log denominator) terms/atoms for weighted CN at a dyadic t.

    The conclusion still contains the new midpoint evaluation variable.
    Returns point index and nonnegative rational row combination.
    """
    t = _dyadic(t)
    if not all(type(j) is int and 0<=j<len(T) for j in (a,b,z)):
        raise ValueError("unknown label")
    if a == b or t == 0:
        return a, ()
    if t == 1:
        return b, ()
    x,y,s,r = a,b,F(0),F(1)
    X,Y,E = {},{},{}
    while True:
        w = T.mid(x,y)
        q = (s+r)/2
        M = {}
        for D,c in ((X,F(1,2)),(Y,F(1,2)),(E,F(1,4)),
                    ({("cn",w,z):1},F(1,4))):
            _add(M,D,c)
        if t == q:
            return w,_pack(M)
        NE = {k:v/4 for k,v in E.items()}
        if t < q:
            _add(NE,{("half",w,x,1):F(1,4)})
            y,r,Y = w,q,M
        else:
            _add(NE,{("half",w,y,1):F(1,4)})
            x,s,X = w,q,M
        E = NE


def dyadic_quad(T,a,b,c,d,t,s):
    """Compile the weighted 4-point cut for (a,b)|(c,d), dyadic parameters."""
    t,s = _dyadic(t),_dyadic(s)
    q,A = dyadic_trace(T,c,d,a,s)
    q2,B = dyadic_trace(T,c,d,b,s)
    assert q == q2
    p,P = dyadic_trace(T,a,b,q,t)
    M = {("nonneg",p,q):F(1)}
    for cert,coef in ((A,1-t),(B,t),(P,F(1))):
        _add(M,{k:v for v,k in cert},coef)
    return _pack(M)
