"""A489: exact shared-edge two-cap collar, then sound six-pole Kempe pruning.
Standard library only. The fixed point is necessary, not a realization test.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
import re

MASKS=tuple(i for i in range(64) if i.bit_count()==2)
DIAG=frozenset(('13','14','24','25','35'))
PAIRS=tuple(''.join(map(str,i)) for i in combinations(range(1,6),2))
TYPES=('star',)+tuple(a+b for a,b in combinations_with_replacement(PAIRS,2))
COMMON=frozenset(a+b for a,b in combinations(PAIRS,2) if a in DIAG or b in DIAG)
DROPS_35='1345 1435 1445 2445 2545 3545'
DROPS_II=DROPS_35+' 1334 1434 2434 2435 2534 3435'
SOURCE={
 'I':('13 25 35',DROPS_II+' 1424'),
 'II':('13 14 24 25 35',DROPS_II),
 'III':('13 14 25',DROPS_35),
 'IV':('13 24 25',DROPS_35),
 'V':('13 14 24 25',DROPS_35),
 'VI':('13 14 25 35',DROPS_35),
 'VII':('13 14 24 25 35',DROPS_35),
 'VIII':('13 25','1424'),
 'IX':('13 25 35','1424'),
 'X':('13 14 25',''),
 'XI':('13 14 24 25',''),
 'XII':('13 14 24 25 35',''),
}
def menus():
    return {c:(COMMON-set(points.split()))|{x+x for x in loops.split()}
            for c,(loops,points) in SOURCE.items()}

def source_appendix(s):
    """Optional independent parse of PDF-to-text output for MMT Appendix."""
    s=s[s.index('Appendix:'):] 
    s=s[s.index('\nI\n'):s.index('\nXIII\n')]
    A={}
    for n,block in re.findall(r'\n([IVX]+)\n(.*?)(?=\n[IVX]+\n|\Z)',s,re.S):
        A[n]={''.join(sorted((a,b))) if a else c+c
              for a,b,c in re.findall(r'\((\d\d)\)\((\d\d)\)|\[(\d\d)\]',block)}
    return A

def captype(B):
    S=tuple(''.join(str(i+1) for i,m in enumerate(B) if not m>>c&1) for c in range(6))
    if '' in S:return 'star'
    assert sorted(map(len,S))==[2,2,4,4,4,4]
    return ''.join(sorted(x for x in S if len(x)==2))

def states6():
    """Lexical multisets of six even occurrence rows. Each column has degree2."""
    even=tuple(m for m in range(64) if m.bit_count()%2==0)
    A=[]
    def dfs(V,once,twice,j):
        if len(V)==6:
            if twice==63:A.append(V)
            return
        if 2*twice.bit_count()+(once&~twice).bit_count()+6*(6-len(V))<12:return
        for i in range(j,len(even)):
            m=even[i]
            if not m&twice:dfs(V+(m,),once|m,twice|(m&once),i)
    dfs((),0,0,0)
    return tuple(A)

def columns(P):
    return tuple(sum(1<<i for i,m in enumerate(P) if m>>j&1) for j in range(6))

@lru_cache(None)
def path3(U):
    V=[]
    for a in MASKS:
        x=a
        for m in U:
            if x&m:break
            x=63^x^m
        else:V.append((a,x))
    return tuple(V)

def collar(U,V):
    """U=(old leg1,leg5,leg4), V=(new leg1,leg5,leg4) on the outer pole.
    Both hats share the rim edge whose label is 2--3 in each.
    """
    A=path3(U);B=path3(V)
    def view(L,C):
        return frozenset(captype((C[0],u,v,C[2],C[1])) for u,v in L)
    seal=next(((a,b,c,d) for (a,b),(c,d) in product(A,B)
               if not (a&c or b&d) and (a^c)==(b^d)),None)
    return view(B,U),view(A,V),seal

@lru_cache(None)
def pairings(V):
    if not V:return ((),)
    a,*R=V
    return tuple(((a,b),)+F for b in R for F in pairings(tuple(u for u in R if u!=b)))

@lru_cache(None)
def blocks(m):
    V=tuple(i for i in range(6) if m>>i&1)
    return tuple(tuple((1<<a)|(1<<b) for a,b in L) for L in pairings(V))

@lru_cache(None)
def subsets(U):
    S=(0,)
    for a in U:S=S+tuple(x^a for x in S)
    return S

def images(F,P,M):
    G=list(F)
    for (a,b),k in zip(P,M):G[a]^=k;G[b]^=k
    return tuple(sorted(G))

class Sieve:
    def __init__(self):
        self.S=states6();self.j={a:i for i,a in enumerate(self.S)}
        self.labels={t:1<<i for i,t in enumerate(TYPES)}
        self.faces=tuple(collar(columns(F)[:3],columns(F)[3:]) for F in self.S)
        self.summary=tuple((self.code(A),self.code(B),z is not None) for A,B,z in self.faces)
        self.one=tuple(self.options(i,False) for i in range(len(self.S)))
        self.memo={}
    def code(self,A):return sum(self.labels[t] for t in set(A))
    def decode(self,a):return tuple(t for t in TYPES if a&self.labels[t])
    def options(self,j,joint):
        F=self.S[j];all_options=[];one=1<<j
        K=pairings(tuple(range(6))) if joint else tuple(((a,b),) for a,b in combinations(range(6),2))
        for P in K:
            opts=set()
            for L in product(*(blocks(F[a]^F[b]) for a,b in P)):
                Q=tuple(subsets(U) if joint else (U or (0,)) for U in L)
                V={self.j[images(F,P,M)] for M in product(*Q)}
                opts.add(sum(1<<u for u in V)|one)
                if one in opts:break
            if one not in opts:all_options.append(tuple(sorted(opts)))
        return tuple(all_options)
    def get_joint(self,j):
        if j not in self.memo:self.memo[j]=self.options(j,True)
        return self.memo[j]
    def initial(self,old,new):
        u,v=self.code(old),self.code(new)
        return sum(1<<j for j,(a,b,seal) in enumerate(self.summary)
                   if not seal and not (a&~u or b&~v))
    @staticmethod
    def visit(v):
        while v:
            z=v&-v;v^=z;yield z.bit_length()-1
    @lru_cache(None)
    def close(self,v,joint=False):
        sizes=[v.bit_count()]
        while True:
            w=0
            for j in self.visit(v):
                S=self.get_joint(j) if joint else self.one[j]
                if all(any(not (o&~v) for o in L) for L in S):w|=1<<j
            if w==v:return v,tuple(sizes)
            v=w;sizes.append(v.bit_count())
    @lru_cache(None)
    def observed(self,w):
        a=b=0
        for j in self.visit(w):
            u,v,_=self.summary[j];a|=u;b|=v
        return a,b

D5=tuple(tuple((k+j*d)%5+1 for j in range(5)) for k in range(5) for d in (1,-1))
def rename(t,p):
    if t=='star':return t
    re=tuple(''.join(sorted(str(p[int(i)-1]) for i in t[j:j+2])) for j in (0,2))
    return ''.join(sorted(re))

def variants():
    return tuple((c,i,frozenset(V)) for c,S in menus().items() for i,V in enumerate(sorted({
                 tuple(sorted(rename(t,p) for t in S)) for p in D5})))

def admissible_edge(c,V):
    return tuple(sorted({tuple(sorted((p.index(2)+1,p.index(3)+1)))
                        for p in D5 if frozenset(rename(t,p) for t in menus()[c])==V}))

def matrix(Z):
    """Exact labelled-menu ordered counts. Swap the triples for symmetry."""
    G=variants();S=Counter();J=Counter();live=[];attempted=0
    for i,(c,x,U) in enumerate(G):
        a=Z.code(U)
        for d,y,V in G[i:]:
            b=Z.code(V)
            mult=1 if (c,x)==(d,y) else 2
            attempted+=mult
            A=Z.initial(U,V);B,s=Z.close(A)
            if Z.observed(B)!=(a,b):continue
            S[c,d]+=1
            if mult==2:S[d,c]+=1
            C,j=Z.close(B,True)
            if Z.observed(C)==(a,b):
                J[c,d]+=1
                if mult==2:J[d,c]+=1
            live.append((c,x,d,y,A.bit_count(),s,j,Z.observed(C)==(a,b)))
    return attempted,S,J,tuple(live)
