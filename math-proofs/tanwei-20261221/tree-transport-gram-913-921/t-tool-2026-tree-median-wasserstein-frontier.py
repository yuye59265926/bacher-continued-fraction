"""A438: exact Wasserstein perturbation costs for medians on finite metric trees.

Labels are 0..n-1. Edges are (u,v,positive rational length); normalized masses
are nonnegative rational, on vertices (split edges for any interior atoms).
Coordinates t start at the parent of a rooted edge. Integer p >= 1 powers
are exact. Transportation budgets below are W_p^p, not W_p.
"""
from fractions import Fraction as F
from math import lcm,comb
from bisect import bisect_left,bisect_right
from typing import NamedTuple


class Profile(NamedTuple):
    length: F
    coeff: tuple

    def cost(self,t):
        t=F(t)
        if not 0<=t<=self.length:
            raise ValueError("offset outside edge")
        z=F(0)
        for c in reversed(self.coeff): z=z*t+c
        return z

    def budget(self,budget,bits=40):
        """Bracket maximal reachable edge offset; 0 can be a separate vertex."""
        B=F(budget)
        if B<0 or type(bits) is not int or bits<0:
            raise ValueError("nonnegative budget and integer precision required")
        c0,c1=self.coeff[0],self.cost(self.length)
        if c0>B:return {"edge":"sealed","entry":c0,"offset":(F(0),F(0))}
        if c1<=B:return {"edge":"full","entry":c0,"offset":(self.length,self.length)}
        if c0==B:return {"edge":"no positive offset","entry":c0,"offset":(F(0),F(0))}
        a,b=F(0),self.length
        for _ in range(bits):
            c=(a+b)/2
            if self.cost(c)<=B:a=c
            else:b=c
        return {"edge":"partial","entry":c0,"offset":(a,b)}


class _Index:
    """Exact 2D weights/moments, Euler key outside one interval + depth bound."""
    def __init__(self, records, p):
        R=sorted(rec for rec in records if rec[2])
        self.keys=tuple(x[0] for x in R)
        self.n=len(R); self.p=p
        self.sz=1<<(max(1,self.n)-1).bit_length()
        self.tab=[None]*(2*self.sz)
        def build(j,a,b):
            if a>=self.n:return
            P=sorted((d,w) for i,d,w in R[a:min(b,self.n)])
            cur=[0]*(p+1); pref=[tuple(cur)]
            for d,w in P:
                v=w
                for k in range(p+1):
                    cur[k]+=v;v*=d
                pref.append(tuple(cur))
            self.tab[j]=(tuple(d for d,w in P),tuple(pref))
            if b-a>1:
                q=(a+b)//2;build(j*2,a,q);build(j*2+1,q,b)
        build(1,0,self.sz)

    def query(self,radius,exclude):
        z=[0]*(self.p+1)
        if radius<0 or self.n==0:return z
        if exclude is None:I=((0,self.n),)
        else:
            a,b=exclude
            I=((0,bisect_left(self.keys,a)),(bisect_left(self.keys,b),self.n))
        for a,b in I:
            a+=self.sz;b+=self.sz
            while a<b:
                J=[]
                if a&1:J.append(a);a+=1
                if b&1:b-=1;J.append(b)
                for j in J:
                    ds,pr=self.tab[j]
                    for k,x in enumerate(pr[bisect_right(ds,radius)]):z[k]+=x
                a//=2;b//=2
        return z


class MedianTree:
    def __init__(self,edges,masses,p=1):
        w=tuple(map(F,masses));n=len(w)
        if n<1 or any(v<0 for v in w) or sum(w)!=1:
            raise ValueError("masses must form a probability")
        if type(p) is not int or p<1:
            raise ValueError("exact profile tool requires integer p >= 1")
        E=tuple((i,j,F(d)) for i,j,d in edges)
        if len(E)!=n-1 or any(type(i) is not int or type(j) is not int or
             not (0<=i<n and 0<=j<n and i!=j and d>0) for i,j,d in E):
            raise ValueError("positive weighted tree required")
        self.n,self.p=n,p
        self.ws=2*lcm(*(v.denominator for v in w))
        self.ds=lcm(*(d.denominator for i,j,d in E))
        self.w=tuple(int(self.ws*v) for v in w)
        self.G=[[] for v in w]
        self.max_distance=0
        for i,j,d in E:
            z=int(self.ds*d);self.G[i].append((j,z));self.G[j].append((i,z))
            self.max_distance+=z
        P,L,O=self._orient(0,check=True)
        A=self._sub(P,O,self.w)
        r=next(i for i in range(n) if all((
                self.ws-A[i] if P[i]==j else A[j])<=self.ws//2 for j,d in self.G[i]))
        self.root=r
        P,L,O=self._orient(r)
        self.parent,self.length,self.order=P,L,tuple(O)
        self.sub_mass=self._sub(P,O,self.w)
        self.tin=[0]*n
        for k,i in enumerate(O):self.tin[i]=k
        self.sub_size=self._sub(P,O,(1,)*n)
        self._cached={}
        self._binom=tuple(tuple(comb(k,a) for a in range(k+1)) for k in range(p+1))
        self._cd=[[] for v in w]; self._blocked=[False]*n
        self._decompose(r)

    def _orient(self,start,check=False):
        P=[-2]*self.n;L=[0]*self.n;P[start]=-1;O=[]
        stack=[start]
        while stack:
            i=stack.pop();O.append(i)
            for j,d in self.G[i]:
                if j==P[i]:continue
                if P[j]!=-2:raise ValueError("input is not a tree")
                P[j]=i;L[j]=d;stack.append(j)
        if len(O)!=self.n:raise ValueError("input is disconnected")
        return P,L,O

    @staticmethod
    def _sub(P,O,w):
        A=list(w)
        for i in reversed(O[1:]):A[P[i]]+=A[i]
        return A

    def _walk(self,start,avoid=-1):
        R=[(start,avoid,0)]
        for i,pr,d in R:
            for j,z in self.G[i]:
                if j!=pr and not self._blocked[j]:
                    R.append((j,i,d+z))
        return R

    def _decompose(self,start):
        R=self._walk(start)
        P={i:pr for i,pr,d in R}; N={i:1 for i,pr,d in R};n=len(R)
        for i,pr,d in reversed(R[1:]):N[pr]+=N[i]
        c=next(i for i,pr,d in R if all((
            n-N[i] if P[i]==j else N[j])<=n//2
            for j,z in self.G[i] if not self._blocked[j]))
        self._blocked[c]=True
        groups=[(j,self._walk(j,c),d) for j,d in self.G[c] if not self._blocked[j]]
        def recs(points,shift):
            return [(self.tin[i],d+shift,self.w[i]) for i,pr,d in points]
        group_records=[recs(L,d) for j,L,d in groups]
        all_rec=[(self.tin[c],0,self.w[c])]+[a for s in group_records for a in s]
        whole=_Index(all_rec,self.p)
        self._cd[c].append((0,whole,None))
        for (j,L,shift),records in zip(groups,group_records):
            part=_Index(records,self.p)
            for i,pr,d in L:self._cd[i].append((d+shift,whole,part))
        for j,L,d in groups:self._decompose(j)

    def _vertex(self,v):
        if type(v) is not int or not 0<=v<self.n:
            raise ValueError("invalid vertex")

    def _prefix_scaled(self,v,excluded,R):
        I=None if excluded is None else (
            self.tin[excluded],self.tin[excluded]+self.sub_size[excluded])
        M=[0]*(self.p+1)
        for d,X,Y in self._cd[v]:
            bound=R-d
            if bound<0:continue
            A=X.query(bound,I)
            if Y is not None:A=[a-b for a,b in zip(A,Y.query(bound,I))]
            for k in range(self.p+1):
                M[k]+=sum(self._binom[k][j]*d**(k-j)*A[j] for j in range(k+1))
        return M

    def outside_prefix(self,vertex,excluded,radius):
        """Weighted moments of distances 0..p, omit an entire rooted subtree."""
        self._vertex(vertex)
        if excluded is not None:self._vertex(excluded)
        r=F(radius)*self.ds
        M=self._prefix_scaled(vertex,excluded,r.numerator//r.denominator)
        return tuple(F(z,self.ws*self.ds**k) for k,z in enumerate(M))

    def edge_profile(self,child):
        """Polynomial for edge parent[child] -> child, using t>0 convention."""
        self._vertex(child)
        v=self.parent[child]
        if v<0:raise ValueError("root has no incoming edge")
        if child in self._cached:return self._cached[child]
        need=self.ws//2-self.sub_mass[child]
        if need<0:raise ArithmeticError("root is not a valid median")
        if not need:M=[0]*(self.p+1)
        else:
            lo,hi=0,self.max_distance
            while lo<hi:
                mid=(lo+hi)//2
                if self._prefix_scaled(v,child,mid)[0]>=need:hi=mid
                else:lo=mid+1
            M=self._prefix_scaled(v,child,lo-1)
            miss=need-M[0]
            for k in range(self.p+1):M[k]+=miss*lo**k
        C=[F(0)]*(self.p+1)
        for k,z in enumerate(M):
            C[self.p-k]=F(self._binom[self.p][k]*z,self.ws*self.ds**k)
        X=Profile(F(self.length[child],self.ds),tuple(C))
        self._cached[child]=X
        return X

    def vertex_cost(self,v):
        self._vertex(v)
        if v==self.root:return F(0)
        X=self.edge_profile(v)
        return X.cost(X.length)

    def _dist(self,start):
        P,L,O=self._orient(start)
        A=[0]*self.n
        for i in O[1:]:A[i]=A[P[i]]+L[i]
        return A

    def segment_cost(self,x,y):
        """Both endpoints must be medians of ONE common perturbed probability."""
        self._vertex(x);self._vertex(y)
        if x==y:return {"cost":self.vertex_cost(x),"moves":None}
        A=self._dist(x);B=self._dist(y);ell=A[y]
        left=[0 if B[z]==A[z]+ell else A[z]**self.p for z in range(self.n)]
        right=[0 if A[z]==B[z]+ell else B[z]**self.p for z in range(self.n)]
        need=self.ws//2; total=0; moves=[]
        for z in sorted(range(self.n),key=lambda i:(left[i]-right[i],i)):
            a=min(need,self.w[z]);b=self.w[z]-a;need-=a
            total+=a*left[z]+b*right[z]
            if a:moves.append((z,z if left[z]==0 else x,F(a,self.ws)))
            if b:moves.append((z,z if right[z]==0 else y,F(b,self.ws)))
        return {"cost":F(total,self.ws*self.ds**self.p),"moves":tuple(moves)}
