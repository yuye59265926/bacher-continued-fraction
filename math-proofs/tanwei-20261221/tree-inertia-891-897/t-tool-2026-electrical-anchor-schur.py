"""A416: exact electrical Schur test for off-level terminal additions.
Rooted tree parent[0]=-1, ell[0]=0, parent[i]<i, ell[i]>0.
Attach data are distances, not distance squares. Standard library only.
"""
from fractions import Fraction as F

def dot(x,y): return sum((a*b for a,b in zip(x,y)),F(0))

class Tree:
    def __init__(self,parent,lengths):
        self.p=tuple(parent);self.ell=tuple(map(F,lengths))
        if not self.p or len(self.p)!=len(self.ell) or self.p[0]!=-1 or self.ell[0]!=0:
            raise ValueError("invalid rooted tree")
        self.h=[F(0)]
        for i in range(1,len(self.p)):
            j=self.p[i]
            if not isinstance(j,int) or not 0<=j<i or self.ell[i]<=0:
                raise ValueError("strict earlier parent and positive edge required")
            self.h.append(self.h[j]+self.ell[i])
    def lca(self,i,j):
        while i!=j:
            if i>j:i=self.p[i]
            else:j=self.p[j]
        return i
    def dist(self,i,j):
        return self.h[i]+self.h[j]-2*self.h[self.lca(i,j)]

class Anchor:
    def __init__(self,tree,anchors):
        self.tree=tree;self.anchors=tuple(anchors)
        if not self.anchors or len(set(self.anchors))!=len(self.anchors) or min(self.anchors)<=0 or max(self.anchors)>=len(tree.p):
            raise ValueError("distinct non-root anchors required")
        H=tree.h[self.anchors[0]]
        if any(tree.h[i]!=H for i in self.anchors):raise ValueError("anchors must be equidepth")
        S={0}
        for i in self.anchors:
            while i not in S:S.add(i);i=tree.p[i]
        self.order=tuple(sorted(S));self.children={i:[] for i in S};self.R={}
        for i in self.order[1:]:
            j=tree.p[i];self.children[j].append(i)
            self.R[i]=2*((H-tree.h[j])**2-(H-tree.h[i])**2)
            assert self.R[i]>0
        self.G={};self.g={}
        for i in self.order[:0:-1]:
            if not self.children[i]:self.g[i]=1/self.R[i]
            else:
                self.G[i]=sum(self.g[j] for j in self.children[i])
                self.g[i]=self.G[i]/(1+self.R[i]*self.G[i])
        self.u=self.solve([1]*len(self.anchors));self.sigma=sum(self.u)
        self.w=tuple(x/self.sigma for x in self.u)
        self.r2=2*H*H-1/self.sigma
    def solve(self,values):
        v=tuple(map(F,values))
        if len(v)!=len(self.anchors):raise ValueError("anchor column mismatch")
        b=dict(zip(self.anchors,v))
        for i in self.order[:0:-1]:
            if i not in b:b[i]=sum(self.g[j]*b[j] for j in self.children[i])/self.G[i]
        phi={0:F(0)}
        for i in self.order[1:]:
            if not self.children[i]:phi[i]=b[i]
            else:
                t=self.R[i]*self.G[i]
                phi[i]=(phi[self.tree.p[i]]+t*b[i])/(1+t)
        return tuple((phi[i]-phi[self.tree.p[i]])/self.R[i] for i in self.anchors)
    def P(self,values):
        v=tuple(map(F,values));m=dot(self.w,v)
        return tuple(z-u*m for z,u in zip(self.solve(v),self.u))
    def attach(self,cross,extra):
        cross=tuple(tuple(map(F,r)) for r in cross);extra=tuple(tuple(map(F,r)) for r in extra)
        if any(v<0 for r in cross+extra for v in r):raise ValueError("negative distance")
        C=tuple(tuple(v*v for v in r) for r in cross)
        E=tuple(tuple(v*v for v in r) for r in extra);m=len(C)
        if len(E)!=m or any(len(a)!=m for a in E) or any(E[i][i] for i in range(m)):
            raise ValueError("invalid square extra array")
        if any(E[i][j]!=E[j][i] for i in range(m) for j in range(i)):raise ValueError("asymmetric extra")
        P=tuple(self.P(v) for v in C);v=tuple(dot(self.w,x) for x in C)
        R=tuple(tuple((v[i]+v[j]-2*self.r2-E[i][j])/2-dot(C[i],P[j])/4
                      for j in range(m)) for i in range(m))
        return R,tuple(tuple(w-p/2 for w,p in zip(self.w,g)) for g in P)
    def check_tree(self,extra):
        T=self.tree;I=tuple(extra)
        return self.attach([[T.dist(i,j) for j in self.anchors] for i in I],
                           [[T.dist(i,j) for j in I] for i in I])
    def pendant(self,parent_distances):
        d=tuple(map(F,parent_distances));D=tuple(x*x for x in d)
        if min(d,default=F(0))<0:raise ValueError("negative distance")
        p=self.P(d);q=self.P(D)
        return 1-dot(d,p),2*dot(self.w,d)-dot(d,q),dot(self.w,D)-self.r2-dot(D,q)/4
    def growth_leading(self,parent_distances,speeds):
        d=tuple(tuple(map(F,row)) for row in parent_distances)
        t=tuple(map(F,speeds));n=len(d)
        if len(t)!=n or not n or min(t)<=0:raise ValueError("positive speed per pendant")
        P=tuple(self.P(x) for x in d)
        return tuple(tuple(t[i]*t[j]*(2*(i==j)-1-dot(d[i],P[j])) for j in range(n)) for i in range(n))

def psd(R):
    """Exact congruence. (True,rank) or (False,rational negative direction)."""
    A=[list(map(F,r)) for r in R]; n=len(A)
    if any(len(r)!=n for r in A) or any(A[i][j]!=A[j][i] for i in range(n) for j in range(i)):
        raise ValueError("symmetric square matrix required")
    Z=[[F(i==j) for j in range(n)] for i in range(n)];rank=0
    while A:
        k=len(A)
        for i in range(k):
            if A[i][i]<0:return False,tuple(Z[i])
        p=next((i for i in range(k) if A[i][i]>0),None)
        if p is None:
            for i in range(k):
                for j in range(i):
                    if A[i][j]:
                        s=-1 if A[i][j]>0 else 1
                        return False,tuple(x+s*y for x,y in zip(Z[i],Z[j]))
            return True,rank
        I=[i for i in range(k) if i!=p];U=[A[i][p]/A[p][p] for i in I]
        Z=[[x-r*y for x,y in zip(Z[i],Z[p])] for i,r in zip(I,U)]
        A=[[A[i][j]-r*A[p][j] for j in I] for i,r in zip(I,U)]
        rank+=1
    return True,rank

def lift(weights,t):
    t=tuple(map(F,t));W=tuple(weights)
    if len(t)!=len(W):raise ValueError("residual coefficient mismatch")
    return tuple(-dot(t,x) for x in zip(*W))+t
