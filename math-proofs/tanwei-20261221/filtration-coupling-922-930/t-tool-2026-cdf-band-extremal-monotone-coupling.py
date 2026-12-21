"""A452: sharp optimistic and pessimistic monotone coupling in CDF bands.

Each band is (strictly increasing support, lower CDF, upper CDF).
Each arrow (u,v,g) asks X_v >= g(X_u), with g None (identity) or a
nondecreasing image table on the full support of u. Marginal uncertainty
is independent across vertices; the variables in a joint are not.
Optimistic permits cycles; pessimistic requires DAG. Exact Fractions.
"""
from fractions import Fraction as F
from bisect import bisect_right
from heapq import heappush,heappop
from collections import deque

class Bands:
    def __init__(self,bands,arrows):
        self.Z=[];self.L=[];self.U=[]
        for z,l,u in bands:
            z,l,u=tuple(map(F,z)),tuple(map(F,l)),tuple(map(F,u))
            if not(len(z)==len(l)==len(u)>0) or any(a>=b for a,b in zip(z,z[1:])):
                raise ValueError("bad band support")
            if l[-1]!=1 or u[-1]!=1 or min(l+u)<0 or any(a>b for a,b in zip(l,u)):
                raise ValueError("invalid CDF band")
            if any(a>b for a,b in zip(l,l[1:])) or any(a>b for a,b in zip(u,u[1:])):
                raise ValueError("nonmonotone band")
            self.Z.append(z);self.L.append(l);self.U.append(u)
        self.n=len(self.Z)
        if self.n<1:raise ValueError("empty input")
        self.M={}
        for i,j,g in arrows:
            if not(0<=i<self.n and 0<=j<self.n) or (i,j) in self.M:
                raise ValueError("invalid or repeated arrow")
            g=self.Z[i] if g is None else tuple(map(F,g))
            if len(g)!=len(self.Z[i]) or any(x>y for x,y in zip(g,g[1:])):
                raise ValueError("nonmonotone images")
            self.M[i,j]=g

    @staticmethod
    def search(G,source,goal):
        D={source:F(0)};P={};H=[(F(0),source)]
        while H:
            t,u=heappop(H)
            if t!=D[u]:continue
            for v,w,data in G[u]:
                s=t+w
                if v not in D or s<D[v]:
                    D[v]=s;P[v]=(u,w,data);heappush(H,(s,v))
        b=goal(D);path=[]
        while b!=source:
            a,w,data=P[b];path.append((a,b,w,data));b=a
        return D,tuple(reversed(path))

    @staticmethod
    def atoms(law,p):
        ans=[]
        if not p:return ()
        ix=[0]*len(law);r=[A[0][1] for A in law]
        while p:
            q=min(r);assert 0<q<=p
            ans.append((tuple(A[j][0] for A,j in zip(law,ix)),q))
            p-=q
            for i in range(len(law)):
                r[i]-=q
                if p and not r[i]:
                    ix[i]+=1;r[i]=law[i][ix[i]][1]
        return tuple(ans)

    def optimistic(self):
        G=[[]];T=[]
        for Z in self.Z:
            T.append((0,)+tuple(range(len(G),len(G)+len(Z))))
            G.extend([] for _ in Z)
        for i,(l,u,Q) in enumerate(zip(self.L,self.U,T)):
            L,U=(F(0),)+l,(F(0),)+u
            for b in range(1,len(Q)):
                for a in range(b):
                    G[Q[a]].append((Q[b],U[b]-L[a],('band',i,a-1,b-1)))
                G[Q[b]].append((Q[b-1],F(0),('reverse',i,b-1)))
        for (i,j),g in self.M.items():
            for k,x in enumerate(self.Z[j]):
                a=bisect_right(g,x)
                G[T[i][a]].append((T[j][k+1],F(0),('arrow',i,j,a-1,k)))
        D,cut=self.search(G,0,lambda D:min((Q[-1] for Q in T),key=lambda i:D[i]))
        p=min(D[Q[-1]] for Q in T)
        H=tuple(tuple(D[i] for i in Q[1:]) for Q in T)
        choose=[];left=[];right=[]
        for Z,L,U,q in zip(self.Z,self.L,self.U,H):
            a=tuple(min(p,x) for x in q)
            r=F(0);old=rr=F(0);Pa=[];Pr=[];Fout=[]
            for x,l,u,t in zip(Z,L,U,a):
                r=max(r,l-t)
                assert l<=t+r<=u
                if t>old:Pa.append((x,t-old))
                if r>rr:Pr.append((x,r-rr))
                Fout.append(t+r);old,rr=t,r
            assert t+r==1
            left.append(Pa);right.append(Pr);choose.append(tuple(Fout))
        atoms=self.atoms(left,p)+self.atoms(right,1-p)
        assert p==sum(w for a,b,w,data in cut)
        images={(i,j):dict(zip(self.Z[i],g)) for (i,j),g in self.M.items()}
        assert sum(w for x,w in atoms if all(x[j]>=g[x[i]] for (i,j),g in images.items()))==p
        return dict(mass=p,selected_cdfs=choose,atoms=atoms,cut=cut)

    def pessimistic(self):
        """Minimize optimal success over marginal choices; only for a DAG."""
        O=[[] for Z in self.Z];r=[0]*self.n
        for i,j in self.M:O[i].append(j);r[j]+=1
        Q=deque(i for i,x in enumerate(r) if not x);k=0
        while Q:
            i=Q.popleft();k+=1
            for j in O[i]:
                r[j]-=1
                if not r[j]:Q.append(j)
        if k<self.n:raise ValueError("pessimistic method requires a DAG")
        G=[[],[]];I=[];O=[]
        for Z in self.Z:
            m=len(Z)+1
            I.append(tuple(range(len(G),len(G)+m)));G.extend([] for _ in range(m))
            O.append(tuple(range(len(G),len(G)+m)));G.extend([] for _ in range(m))
        for i,(l,u,X,Y) in enumerate(zip(self.L,self.U,I,O)):
            L,U=(F(0),)+l,(F(0),)+u
            G[0].append((X[0],F(0),('start',i)))
            G[Y[-1]].append((1,F(0),('end',i)))
            for a,inode in enumerate(X):
                for b,onode in enumerate(Y):
                    w=max(F(0),L[b]-U[a]) if a<b else F(0)
                    G[inode].append((onode,w,('slab',i,a-1,b-1)))
        for (i,j),g in self.M.items():
            for b,x in enumerate(self.Z[j],1):
                a=bisect_right(g,x)
                G[O[i][a]].append((I[j][b],F(0),('arrow',i,j,a-1,b-1)))
        D,cut=self.search(G,0,lambda D:1);p=D[1]
        opt=list(self.L)
        for a,b,w,data in cut:
            if data[0]!='slab':continue
            i,l,h=data[1:]
            if l>=0 and l<h:
                opt[i]=tuple(v if j<l else max(v,self.U[i][l])
                             for j,v in enumerate(self.L[i]))
        fixed=Bands([(Z,l,l) for Z,l in zip(self.Z,opt)],
                    [(i,j,g) for (i,j),g in self.M.items()]).optimistic()
        assert fixed['mass']==p
        return dict(mass=p,selected_cdfs=tuple(opt),cut=cut,atoms=fixed['atoms'])
