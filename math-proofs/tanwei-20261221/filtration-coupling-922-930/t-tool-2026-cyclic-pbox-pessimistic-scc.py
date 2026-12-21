"""A453: pessimistic finite CDF-box coupling on cyclic monotone graphs.

Uses sibling A452 for band validation and a fixed-marginal primal coupling.
General solver parameter: threshold count in largest cyclic SCC.
An identity-equality SCC with a common support has a polynomial solver.
"""
from fractions import Fraction as F
from collections import defaultdict
from bisect import bisect_right
from pathlib import Path
import runpy

DEP="t-tool-2026-cdf-band-extremal-monotone-coupling.py"
def bands_class():
    return runpy.run_path(str(Path(__file__).with_name(DEP)))['Bands']

def scc(u):
    """Topologically sorted SCCs from adjacency sets."""
    seen=set();ends=[]
    for i in range(len(u)):
        if i in seen:continue
        S=[(i,False)]
        while S:
            j,done=S.pop()
            if done:ends.append(j);continue
            if j in seen:continue
            seen.add(j);S.append((j,True))
            S.extend((v,False) for v in sorted(u[j]) if v not in seen)
    rev=[set() for _ in u]
    for i,R in enumerate(u):
        for j in R:rev[j].add(i)
    seen.clear();ans=[]
    for i in reversed(ends):
        if i in seen:continue
        Q=[i];seen.add(i)
        for j in Q:
            for z in rev[j]-seen:
                seen.add(z);Q.append(z)
        ans.append(tuple(sorted(Q)))
    return tuple(ans)

def cost(B,i,a,b):
    if b<=a:return F(0)
    return max(F(0),B.L[i][b]-(B.U[i][a] if a>=0 else 0))

def select(B,path):
    """Jointly realize the lower masses of disjoint, non-adjacent runs."""
    starts=[set() for i in range(B.n)]
    for rec in path:
        if rec[0]=='run':
            _,i,a,b=rec
            if a>=0:starts[i].add(a)
    chosen=[]
    for i,L in enumerate(B.L):
        h=F(0);out=[]
        for k,a in enumerate(L):
            if k in starts[i]:h=max(h,B.U[i][k])
            out.append(max(h,a))
        chosen.append(tuple(out))
    return tuple(chosen)

class CyclicPessimistic:
    def __init__(self,bands,arrows):
        self.Base=bands_class()
        self.B=self.Base(bands,arrows)
        n=self.B.n;X=[set() for _ in range(n)]
        self.cross=defaultdict(list);self.source=[]
        for (i,j),f in self.B.M.items():
            for k,z in enumerate(self.B.Z[j]):
                a=bisect_right(f,z)-1
                S=(i,a);T=(j,k)
                name=('arrow',i,a,j,k)
                if a<0:self.source.append((T,name))
                else:self.cross[S].append((T,name));X[i].add(j)
        self.C=scc(X);self.cid={v:i for i,Z in enumerate(self.C) for v in Z}
        assert all(self.cid[i]<=self.cid[j] for i,R in enumerate(X) for j in R)

    def solve(self,max_scc=17):
        B=self.B
        def choose(D,key,d,P):
            if key not in D or d<D[key][0]:D[key]=(d,P)
        incoming={}
        for xy,P in self.source:choose(incoming,xy,F(0),(P,))
        sinks=[]
        sizes=[]
        for c,C in enumerate(self.C):
            v=C[0]
            A=[(i,k) for i in C for k in range(len(B.Z[i]))]
            best={}
            if len(C)==1 and not any(t[0]==v for x in A for t,e in self.cross[x]):
                for i,b in A:
                    choose(best,(i,b),cost(B,i,-1,b),(('run',i,-1,b),))
                    for _,a in A:
                        if (i,a) not in incoming:continue
                        d,P=incoming[i,a]
                        move=() if a==b else (('run' if a<b else 'down',i,a,b),)
                        choose(best,(i,b),d+cost(B,i,a,b),P+move)
            else:
                sizes.append(len(A))
                if len(A)>max_scc:raise ValueError("cyclic SCC exceeds threshold-state cap")
                idx={x:j for j,x in enumerate(A)}
                bit=lambda x:1<<idx[x]
                states=defaultdict(dict)
                def put(mask,x,recent,d,P):
                    choose(states[mask],(x,recent),d,P)
                for i,t in A:
                    mask=sum(bit((i,k)) for k in range(t+1))
                    put(mask,(i,t),True,cost(B,i,-1,t),(('run',i,-1,t),))
                    if (i,t) in incoming:
                        d,P=incoming[i,t];put(bit((i,t)),(i,t),False,d,P)
                for mask in range(1,1<<len(A)):
                    for (x,recent),(d,P) in states.pop(mask,{}).items():
                        choose(best,x,d,P)
                        i,a=x
                        if a>0 and not(mask&bit((i,a-1))):
                            t=(i,a-1);put(mask|bit(t),t,False,d,P+(('down',i,a,a-1),))
                        if not recent:
                            m=mask
                            for b in range(a+1,len(B.Z[i])):
                                t=(i,b);w=bit(t)
                                if m&w:break
                                m|=w
                                put(m,t,True,d+cost(B,i,a,b),P+(('run',i,a,b),))
                        for t,rec in self.cross[x]:
                            if self.cid[t[0]]==c and not(mask&bit(t)):
                                put(mask|bit(t),t,False,d,P+(rec,))
            for x,(d,P) in best.items():
                if x[1]==len(B.Z[x[0]])-1:sinks.append((d,P))
                for t,rec in self.cross[x]:
                    if self.cid[t[0]]!=c:choose(incoming,t,d,P+(rec,))
        p,path=min(sinks,key=lambda v:v[0])
        return self.complete(p,path,sizes)

    def complete(self,p,path,sizes):
        B=self.B;C=select(B,path)
        fixed=self.Base([(z,a,a) for z,a in zip(B.Z,C)],
                        [(i,j,f) for (i,j),f in B.M.items()]).optimistic()
        assert fixed['mass']==p
        return dict(mass=p,threshold_path=path,selected_cdfs=C,
                    atoms=fixed['atoms'],cyclic_sizes=tuple(sizes))

    def equality(self):
        """Polynomial robust worst when all vertices form one identity SCC
        and have the same fixed support. No SCC mask search is used."""
        B=self.B
        if len(self.C)!=1 or any(x!=B.Z[0] for x in B.Z) or any(
           f!=B.Z[i] for (i,j),f in B.M.items()):
            raise ValueError("require one identity SCC on a common support")
        k=len(B.Z[0]);n=B.n;D=[];Q=[]
        for b in range(k):
            row=[]
            for i in range(n):
                opt=(cost(B,i,-1,b),(('run',i,-1,b),))
                for a in range(b):
                    prev=next((v for v in Q[a] if v[1]!=i),None)
                    if prev is None:continue
                    j=prev[1];d,path=D[a][j]
                    c=d+cost(B,i,a,b)
                    if c<opt[0]:opt=(c,path+(('run',i,a,b),))
                row.append(opt)
            D.append(row)
            Q.append(sorted((d,i) for i,(d,P) in enumerate(row))[:2])
        p,path=min(D[-1],key=lambda a:a[0])
        return self.complete(p,path,())
