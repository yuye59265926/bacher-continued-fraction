"""A439: exact marginal repair on a finite binary state space.

State integer encodes a set of labels with indicator 1; this is a probability model. Input probabilities and caps rational.
Cost is powered Hamming distance (integer power >=1 in this checker).
"""
from collections import defaultdict,deque
from fractions import Fraction as F
from math import ceil


def _vec(v):
    p=tuple(map(F,v))
    if any(not 0<=x<=1 for x in p):
        raise ValueError("a probability vector was expected")
    return p


def _law(n,law):
    if type(n) is not int or n<1:raise ValueError("positive dimension required")
    X={}
    for s,w in law.items():
        w=F(w)
        if type(s) is not int or not 0<=s<(1<<n) or w<0:
            raise ValueError("bad binary atom or mass")
        if w:X[s]=w
    if sum(X.values())!=1:raise ValueError("law must have unit mass")
    return dict(sorted(X.items()))


def _bits(s):
    while s:
        v=s&-s
        yield v.bit_length()-1
        s-=v


def marginals(n,law):
    p=[F(0)]*n
    for s,w in _law(n,law).items():
        for j in _bits(s):p[j]+=w
    return tuple(p)


def balanced_subsets(probabilities):
    """Sparse exact law of sets of floor/ceil total size, with given marginals."""
    p=_vec(probabilities)
    k=ceil(sum(p))
    if not k:return {0:F(1)}
    ext=p+(k-sum(p),)
    L=[F(0)]
    for q in ext:L.append(L[-1]+q)
    end=sorted({F(0),F(1),*(a%1 for a in L)})
    Q=defaultdict(F)
    for a,b in zip(end,end[1:]):
        u=(a+b)/2;s=0
        for j in range(len(p)):
            h=ceil(L[j]-u)
            if L[j]<=u+h<L[j+1]:
                s|=1<<j
        Q[s]+=b-a
    return dict(Q)


def nested_law(p):
    p=_vec(p);end=sorted({F(0),F(1),*p}); Q=defaultdict(F)
    for a,b in zip(end,end[1:]):
        u=(a+b)/2
        Q[sum(1<<i for i,q in enumerate(p) if u<q)]+=b-a
    return dict(Q)


class _Flow:
    def __init__(self,n):
        self.G=[[] for _ in range(n)]

    def arc(self,u,v,cap,cost=0):
        e=[v,len(self.G[v]),F(cap),F(cost)]
        back=[u,len(self.G[u]),F(0),-F(cost)]
        self.G[u].append(e);self.G[v].append(back)
        return e

    def used(self,e):
        return self.G[e[0]][e[1]][2]

    def distances(self,start=None):
        n=len(self.G)
        D=[F(0)]*n if start is None else [None]*n
        if start is not None:D[start]=F(0)
        for _ in range(n):
            improved=False
            for i,L in enumerate(self.G):
                if D[i] is None:continue
                for v,j,c,w in L:
                    if not c:continue
                    z=D[i]+w
                    if D[v] is None or z<D[v]:
                        D[v]=z;improved=True
            if not improved:return D
        raise ArithmeticError("negative cycle in residual flow")

    def send(self,s,t,amount):
        total=F(0);fee=F(0)
        while total<amount:
            d=self.distances(s)
            if d[t] is None:break
            # A shortest tight path without reliance on predecessor tie order.
            prev={s:None};todo=deque([s])
            while t not in prev and todo:
                i=todo.popleft()
                for e in self.G[i]:
                    v,j,c,w=e
                    if c and v not in prev and d[v]==d[i]+w:
                        prev[v]=e;todo.append(v)
            if t not in prev:raise ArithmeticError("no tight shortest path")
            arcs=[];v=t
            while v!=s:
                e=prev[v];arcs.append(e);v=self.G[e[0]][e[1]][0]
            z=min(amount-total,*[e[2] for e in arcs])
            for e in arcs:e[2]-=z;self.G[e[0]][e[1]][2]+=z
            total+=z;fee+=z*d[t]
        return total,fee


def _problem(n,law,caps,power):
    X=_law(n,law);b=_vec(caps)
    if len(b)!=n or type(power) is not int or power<1:
        raise ValueError("n caps and integer power >=1 needed")
    p=marginals(n,X)
    q=tuple(max(F(0),a-z) for a,z in zip(p,b))
    return X,p,q


def dual_value(n,law,q,power,potential):
    """Compute exact dual lower bound, independent of any candidate coupling."""
    X=_law(n,law); q=tuple(map(F,q)); L=tuple(map(F,potential))
    if len(L)!=n or len(q)!=n or type(power) is not int or power<1:
        raise ValueError("wrong variables or power")
    C=sum((q[i]*L[i] for i in range(n)),F(0))
    for s,w in X.items():
        V=sorted((L[i] for i in _bits(s)),reverse=True)
        bonus=sum((max(F(0),x-(j**power-(j-1)**power))
                   for j,x in enumerate(V,1)),F(0))
        C-=w*bonus
    return C


def solve(n,law,caps,power=2):
    """Exact cost, optimal sparse monotone coupling, and rational dual witness."""
    X,p,q=_problem(n,law,caps,power)
    M=len(X);s0=0; t=M+n+1
    G=_Flow(t+1); source_edges={}
    for k,(s,w) in enumerate(X.items(),1):
        I=tuple(_bits(s))
        for j in range(1,len(I)+1):
            G.arc(s0,k,w,j**power-(j-1)**power)
        source_edges[s]={i:G.arc(k,M+1+i,w) for i in I}
    for i,x in enumerate(q):
        G.arc(M+1+i,t,x)
    got,C=G.send(s0,t,sum(q))
    if got!=sum(q):raise ArithmeticError("repair must be feasible")
    plan=[]
    for s,w in X.items():
        I=tuple(source_edges[s])
        E=tuple(G.used(source_edges[s][i])/w for i in I)
        for local,z in balanced_subsets(E).items():
            removed=sum(1<<I[j] for j in _bits(local))
            plan.append((s,s^removed,w*z))
    D=G.distances()
    L=tuple(D[M+1+i]-D[s0] for i in range(n))
    value=dual_value(n,X,q,power,L)
    if value!=C or not verify_plan(n,X,caps,power,plan,C,q):
        raise ArithmeticError("certificate validation failure")
    return {"cost":C,"plan":tuple(plan),"dual":L,"demands":q,"marginals":p}


def verify_plan(n,law,caps,power,plan,claimed,demands=None):
    """Check mass, no upward flips, all caps, and the claimed rational cost."""
    X,p,q=_problem(n,law,caps,power)
    b=_vec(caps)
    U=defaultdict(F);v=[F(0)]*n;C=F(0)
    for x,y,w0 in plan:
        w=F(w0)
        if x not in X or type(y) is not int or y<0 or y&x!=y or w<0:
            return False
        U[x]+=w;C+=w*(x^y).bit_count()**power
        for i in _bits(y):v[i]+=w
    return (dict(U)==X and all(a<=z for a,z in zip(v,b)) and C==F(claimed)
            and (demands is None or tuple(a-b for a,b in zip(p,v))==tuple(demands)))


def hall(n,law,caps):
    """Does some minimum-total-flips plan move at most one coordinate per draw?"""
    X,p,q=_problem(n,law,caps,1); M=len(X);t=M+n+1;A=sum(q);G=_Flow(t+1)
    for k,(s,w) in enumerate(X.items(),1):
        G.arc(0,k,w)
        for i in _bits(s):G.arc(k,M+1+i,A+1)
    for i,z in enumerate(q):G.arc(M+1+i,t,z)
    got,c=G.send(0,t,A)
    if got==A:return {"status":"yes"}
    d=G.distances(0)
    J=tuple(i for i in range(n) if d[M+1+i] is None)
    u=sum((q[i] for i in J),F(0))
    mask=sum(1<<i for i in J)
    v=sum((w for s,w in X.items() if s&mask),F(0))
    if u<=v:raise ArithmeticError("invalid deficient Hall cut")
    return {"status":"no","coordinates":J,"needed":u,"available":v}


def interpolate(x,power):
    x=F(x)
    if x<0 or type(power) is not int or power<1:raise ValueError("bad cost input")
    m=x.numerator//x.denominator;theta=x-m
    return (1-theta)*m**power+theta*(m+1)**power


def envelope(p,caps,power=2):
    """Sharp best/worst repair cost among ALL source laws with these marginals."""
    p,b=_vec(p),_vec(caps);n=len(p)
    if n<1 or len(b)!=n or type(power) is not int or power<1:
        raise ValueError("bad dimension or power")
    q=tuple(max(F(0),a-c) for a,c in zip(p,b))
    lows=defaultdict(F);LP=defaultdict(F)
    for removed,w in balanced_subsets(q).items():
        I=tuple(i for i in range(n) if not (removed>>i)&1)
        z=tuple((p[i]-q[i])/(1-q[i]) if q[i]!=1 else F(0) for i in I)
        for local,h in nested_law(z).items():
            keep=sum(1<<I[j] for j in _bits(local))
            s=removed|keep
            lows[s]+=w*h;LP[s,keep]+=w*h
    lower=interpolate(sum(q),power)
    P=tuple((s,t,v) for (s,t),v in sorted(LP.items()))
    if marginals(n,lows)!=p or not verify_plan(n,lows,b,power,P,lower,q):
        raise ArithmeticError("bad extremal coupling")
    highs=nested_law(p); U=solve(n,highs,b,power)
    return {"best":lower,"best_law":dict(lows),"best_plan":P,
            "worst":U["cost"],"worst_law":highs,"worst_solution":U}



def dependence_charge(n,law,power,potential):
    """Fixed-dual difference against the nested source, with threshold witnesses.

    If this potential optimizes the observed source, value is a lower bound
    on the worst-law cost minus the observed-law cost; if it optimizes the
    nested source, value is an upper bound. No optimality is assumed here.
    """
    X=_law(n,law)
    L=tuple(map(F,potential))
    if len(L)!=n or type(power) is not int or power<1:
        raise ValueError("wrong potential dimension or power")
    p=marginals(n,X)
    C=tuple(F(j**power-(j-1)**power) for j in range(1,n+1))
    end=sorted({F(0),*C,*(z for z in L if z>0)})
    witnesses=[]
    for a,b in zip(end,end[1:]):
        t=(a+b)/2
        k=sum(c<t for c in C)
        I=tuple(i for i,v in enumerate(L) if v>t)
        if not k or not I:continue
        mask=sum(1<<i for i in I)
        actual=sum((w*min((s&mask).bit_count(),k) for s,w in X.items()),F(0))
        best=sum(sorted((p[i] for i in I),reverse=True)[:k],F(0))
        if actual<best:raise ArithmeticError("incorrect threshold inequality")
        if actual>best:
            witnesses.append((a,b,I,k,actual,best))
    return {"gap":sum(((b-a)*(actual-best) for a,b,I,k,actual,best in witnesses),F(0)),
            "witnesses":tuple(witnesses)}
