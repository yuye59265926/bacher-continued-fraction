"""A278. Ambient E-optimal raw-cut experiments on known graph support.

Generic cut-space parity-count certificate; exact unicyclic classifier
and construction (other components may be trees). Python >=3.10.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product, combinations
from math import lcm


def ambient(m):
    """Best possible E value if every binary vector on m edges is legal."""
    if m<2:
        raise ValueError("require at least two unknown edges")
    r=m//2
    return F(r*(m-r),m*(m-1))


def _bound(l,t,r):
    m=l+t
    mu=F(l*r,m)
    nu=F(l*t*r*(m-r),m*m*(m-1))
    J=tuple(j for j in range(max(0,r-t),min(l,r)+1) if j%2==0)
    if not J or not J[0]<=mu<=J[-1]:
        return None
    lo=max(j for j in J if j<=mu)
    hi=min(j for j in J if j>=mu)
    return mu,nu,(lo,hi),(J[0],J[-1])


def _twopoint(mu,a,b):
    if a==b:
        assert mu==a
        return {a:F(1)}
    p=(b-mu)/(b-a)
    return {a:p,b:1-p}


def unicyclic(l,t):
    """Return (r, ((cycle count, probability),...)) or None.

    l>=3 length of unique cycle, t>=0 number of all remaining edges.
    Within each count type choose subsets uniformly in both edge classes.
    """
    if not (isinstance(l,int) and isinstance(t,int) and l>=3 and t>=0):
        raise ValueError("require l>=3 and t>=0")
    m=l+t
    for r in sorted({m//2,(m+1)//2}):
        d=_bound(l,t,r)
        if d is None:
            continue
        mu,nu,(a,b),(c,d)=d
        v0=(mu-a)*(b-mu)
        v1=(mu-c)*(d-mu)
        if v0<=nu<=v1:
            q=F(0) if v1==v0 else (nu-v0)/(v1-v0)
            H={}
            for w,x,y in ((1-q,a,b),(q,c,d)):
                for j,p in _twopoint(mu,x,y).items():
                    H[j]=H.get(j,F(0))+w*p
            return r,tuple((j,p) for j,p in sorted(H.items()) if p)
    return None


def unicyclic_table(l,t):
    """Closed classifier; independent case form compared by replay."""
    if l<3 or t<0:
        raise ValueError("require l>=3 and t>=0")
    m=l+t
    if m%2==0:
        if l%4==0:
            return t!=2
        return l*t >= (4 if l%2==0 else 3)*(m-1)
    if l%4==0:
        return t>=3
    if l%4==2:
        return l*(t+1)>=4*m
    return t!=2


@dataclass(frozen=True)
class CutCountModel:
    n: int
    edges: tuple
    rank: int
    signatures: tuple
    classes: tuple

    @property
    def sizes(self):
        return tuple(map(len,self.classes))

    def legal(self,u):
        if len(u)!=len(self.classes):
            return False
        x=0
        for a,q,s in zip(self.sizes,u,self.signatures):
            if not isinstance(q,int) or not 0<=q<=a:
                return False
            if q&1:
                x^=s
        return x==0

    def central_types(self):
        m=len(self.edges)
        for u in product(*(range(a+1) for a in self.sizes)):
            if sum(u) in (m//2,(m+1)//2) and self.legal(u):
                yield u

    def verify(self,weighted_types):
        """True iff this class-symmetrized law hits the ambient E bound."""
        S=tuple((tuple(u),F(p)) for u,p in weighted_types)
        m=len(self.edges)
        if sum(p for u,p in S)!=1 or any(
            p<0 or not self.legal(u) or sum(u) not in (m//2,(m+1)//2)
            for u,p in S if p
        ):
            return False
        S=tuple((u,p) for u,p in S if p)
        e1=sum(p*sum(u) for u,p in S)/m
        e2=sum(p*sum(u)*(sum(u)-1) for u,p in S)/(m*(m-1))
        for i,a in enumerate(self.sizes):
            if sum(p*u[i] for u,p in S)!=a*e1:
                return False
            if sum(p*u[i]*(u[i]-1) for u,p in S)!=a*(a-1)*e2:
                return False
            for j,b in enumerate(self.sizes[:i]):
                if sum(p*u[i]*u[j] for u,p in S)!=a*b*e2:
                    return False
        return True

    def unicycle_types(self):
        if self.rank!=1:
            raise ValueError("requires exactly one independent cycle")
        i=self.signatures.index(1)
        l=self.sizes[i]
        t=len(self.edges)-l
        ans=unicyclic(l,t)
        if ans is None:
            return None
        r,js=ans
        return tuple((tuple(j if b==1 else r-j for b in self.signatures),p)
                     for j,p in js)

    def side_of(self,cut_edges):
        """Convert a legal set of edge indices to one vertex side."""
        D=set(cut_edges)
        if any(not 0<=i<len(self.edges) for i in D):
            raise ValueError("unknown edge index")
        adj=[[] for _ in range(self.n)]
        for j,(a,b) in enumerate(self.edges):
            adj[a].append((b,int(j in D)))
            adj[b].append((a,int(j in D)))
        bit=[None]*self.n
        for a in range(self.n):
            if bit[a] is not None:
                continue
            bit[a]=0
            stack=[a]
            while stack:
                v=stack.pop()
                for w,b in adj[v]:
                    z=bit[v]^b
                    if bit[w] is None:
                        bit[w]=z
                        stack.append(w)
                    elif bit[w]!=z:
                        raise ValueError("not a legal cut")
        return tuple(i for i,b in enumerate(bit) if b)

    def sample(self,weighted_types,rng):
        """Draw the specified rational type law, then a uniform legal cut."""
        S=tuple((tuple(u),F(p)) for u,p in weighted_types)
        if not self.verify(S):
            raise ValueError("not a certified ambient-optimal law")
        d=lcm(*(p.denominator for u,p in S))
        x=rng.randrange(d)
        for u,p in S:
            y=int(p*d)
            if x<y:
                D=tuple(i for C,q in zip(self.classes,u) for i in rng.sample(C,q))
                return self.side_of(D)
            x-=y
        raise AssertionError("unreachable")


def model(n,edges):
    """Simple graph on 0..n-1; compute fundamental-cycle edge signatures."""
    edges=tuple(tuple(sorted(e)) for e in edges)
    if (n<3 or len(edges)<2 or len(edges)!=len(set(edges)) or
         any(len(e)!=2 or not 0<=e[0]<e[1]<n for e in edges)):
        raise ValueError("require a simple graph with >=2 edges")
    parent=list(range(n))
    tree=[[] for a in range(n)]
    chords=[]
    s=[0]*len(edges)
    def rep(a):
        while a!=parent[a]:
            parent[a]=parent[parent[a]]
            a=parent[a]
        return a
    for j,(a,b) in enumerate(edges):
        x,y=rep(a),rep(b)
        if x==y:
            chords.append(j)
        else:
            parent[x]=y
            tree[a].append((b,j))
            tree[b].append((a,j))
    for k,j in enumerate(chords):
        a,b=edges[j]
        prev={a:(-1,-1)}
        stack=[a]
        while b not in prev:
            u=stack.pop()
            for v,i in tree[u]:
                if v not in prev:
                    prev[v]=(u,i)
                    stack.append(v)
        s[j]|=1<<k
        while b!=a:
            b,i=prev[b]
            s[i]|=1<<k
    groups={}
    for j,x in enumerate(s):
        groups.setdefault(x,[]).append(j)
    sig=tuple(sorted(groups))
    return CutCountModel(n,edges,len(chords),sig,tuple(tuple(groups[x]) for x in sig))
