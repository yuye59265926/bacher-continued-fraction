
"""#946 author cold replay: actual split bodies, connected catalogue, no-wire
certificate and physical doubled graph. Needs A469, A468, A467, A457.
No discovery searches, no external dependencies, do not use -O.
"""
from pathlib import Path
from runpy import run_path
from itertools import combinations,permutations
from collections import Counter
def local(a):return run_path(str(Path(__file__).with_name(a)))
A=local("t-tool-2026-bf-twelve-twin-core.py")
F=local("t-tool-2026-bf-petersen-sixpole-replace.py")
P=local("t-tool-2026-bf-twin-split-quotient.py")
C=local("t-tool-2026-cubic-small-cycle-cuts.py")
def iso(n,A,B):
 def data(A):
  M=[set() for _ in range(n)]
  for u,v in A:M[u].add(v);M[v].add(u)
  D=[]
  for i in range(n):
   R={i:0};Q=[i]
   for u in Q:
    for v in M[u]:
     if v not in R:R[v]=R[u]+1;Q.append(v)
   D.append(tuple(R[j] for j in range(n)))
  K=[(len(M[i]),tuple(sorted((D[i][v],len(M[v])) for v in range(n)))) for i in range(n)]
  return D,K
 A,X=data(A);B,Y=data(B)
 if sorted(X)!=sorted(Y):return False
 S=[tuple(j for j in range(n) if Y[j]==X[i]) for i in range(n)]
 ord=sorted(range(n),key=lambda i:len(S[i]));t={}
 def rec(k,U):
  if k==n:return True
  i=ord[k]
  for j in S[i]:
   if j not in U and all(A[i][a]==B[j][b] for a,b in t.items()):
    t[i]=j
    if rec(k+1,U|{j}):return True
    del t[i]
  return False
 return rec(0,set())
def candidates():
 def path(n):return tuple((i,i+1) for i in range(n-1))
 def cyc(n):return path(n)+((0,n-1),)
 def growing(n,G,k):
  F={tuple(sorted(G))}
  for j in range(n,k):
   Q=set()
   for H in F:
    D=Counter(u for e in H for u in e)
    for u in range(j):
     if D[u]<3:Q.add(tuple(sorted(H+((u,j),))))
   F=Q
  return F
 F8=set().union(*(growing(l,cyc(l),8) for l in range(5,9)))
 F10=set()
 for a in range(1,5):
  for b in range(a,6):
   for c in range(b,9):
    if a+b<5 or a+b+c>11:continue
    n=2;H=[]
    for l in (a,b,c):
     u=0
     for j in range(l-1):H.append(tuple(sorted((u,n))));u=n;n+=1
     H.append(tuple(sorted((u,1))))
    F10|=growing(n,tuple(H),10)
 F10.add(tuple(sorted(cyc(5)+tuple((u+5,v+5) for u,v in cyc(5))+((0,5),))))
 for n,G in ((8,F8),(10,F10)):
  C=[]
  for H in sorted(G):
   if not any(iso(n,H,K) for K in C):C.append(H)
  print("gen",n,len(G),len(C),flush=True)
  for H in C:yield n,H

def labelcheck(n,E,Q,R):
    Z=tuple(sum(1<<j for j,r in enumerate(R) if r>>k&1) for k in range(len(E)))
    P["setup"](n,E,Z)
    assert tuple(sorted(sum(1<<(v-n) for j,e in enumerate(E) if r>>j&1 for v in e if v>=n)
                       for r in R))==Q
def attach(n,H,ports):
    return A["stubgen"](n,H,ports)
def fits(M,T,pi):
    return all(A["renumber"](R,pi) in T for R in M)
def shape_only(Q):
    return tuple(sorted(m.bit_count() for m in Q))==(2,2,2,2,4,4)
def no_fit(n,E,F):
    T=A["menu"](n,E)
    if any(not shape_only(Q) for Q in T):return "shape"
    x=255
    for Q in T:
        for p in Q:
            if p.bit_count()==4:x&=p
    if not x:return "foot"
    assert all(not fits(T,F,pi) for pi in permutations(range(8))
               if x>>pi.index(6)&1)
    return "lists"

def main():
    Q4,Q6=A["data"](4),A["data"](6);assert len(Q4)==2 and len(Q6)==5
    S4,L4=A["enum"](4,8);S6,L6=A["enum"](6,6)
    assert len(L4)==6 and len(L6)==26
    assert sum(T["balanced"] for _,T in S4)==15 and sum(T["balanced"] for _,T in S6)==13
    K,L,=next((K,L) for K,L,x in L4 if x is None)
    assert sum(x is None for _,_,x in L4)==1 and L==(2,2,2,2,2,4)
    n,H,ports,tags=A["body"](K,L);assert n==12 and ports[6]==(10,2)
    G,Z=A["twin_labels"](n,H,ports,tags);body,=P["audit"](12,G,Z)["components"]
    assert body["signs"] is None and len(body["cut"])==8
    M=A["menu"](12,G);assert len(M)==7089 and all(shape_only(Q) for Q in M)
    for Q,R in M.items():labelcheck(12,G,Q,R)
    Q6L=tuple((K,L) for K,L,Q in L6 if Q is None)
    assert len(Q6L)==2
    R6=[]
    for (B,T),pi,w in zip(Q6L,((0,1,2,5,3,4),(0,2,5,1,3,4)),(300,361),strict=True):
        n0,J,D0,V=A["body"](B,T)
        U=A["menu"](n0,attach(n0,J,tuple(u for u,k in D0)),6)
        R6.append((w,len(U)))
        rep="claw" if w==300 else "P4"
        tag,m,E=next(x for x in F["connected_catalogue"]() if x[0]==rep)
        assert fits(F["real_menu"](m,E),U,pi)
    assert R6==[(300,300),(361,361)]
    cases={}
    glue={
      (4,5):("claw",(0,1,2,4,3,5),283), (6,7):("claw",(0,1,2,4,3,5),283),
      (8,9):("C5+leaf",(1,0,4,5,2,3),319),(8,10):("claw",(0,1,2,3,4,5),130),
      (8,11):("C5+leaf",(0,1,5,4,3,2),319)}
    for (i,(v,t)),(j,(w,s)) in combinations(enumerate(ports),2):
        if t!=s:continue
        e=tuple(sorted((v,w)))
        if e in H:continue
        N=[set() for _ in range(12)]
        for a,b in H+(e,):N[a].add(b);N[b].add(a)
        if any(N[u]&N[v] for u,v in H+(e,)) or any(len(N[u]&N[v])>1 for u,v in combinations(range(12),2)):continue
        E=attach(12,H+(e,),tuple(a for k,(a,b) in enumerate(ports) if k not in (i,j)))
        U=A["menu"](12,E,6);rep,pi,w=glue[e];assert len(U)==w
        _,m,X=next(x for x in F["connected_catalogue"]() if x[0]==rep)
        assert fits(F["real_menu"](m,X),U,pi);cases[e]=w
    assert set(cases)==set(glue)
    S=[]
    for k in range(8):
        if k==6:continue
        Q=A["wire_allow"](M,6,k,F["prescribed"]())
        W,E=A["prune_wire"](Q)
        assert not W and len(E)==1 and set(E[0])==Q
        S.append(len(Q))
    assert S==[10,10,10,10,9,15,15]
    tree=[((0,1),(1,2),(2,3),(3,4),(4,5)),((0,1),(0,2),(0,3),(3,4),(4,5)),
          ((0,1),(0,2),(2,3),(0,4),(4,5)),((0,1),(0,2),(0,3),(1,4),(1,5))]
    counts=Counter()
    for m,H0 in [(6,H) for H in tree]+list(candidates()):
        counts[m,no_fit(m,A["stubgen"](m,H0),M)]+=1
    assert counts=={(6,"shape"):2,(6,"foot"):1,(6,"lists"):1,
                     (8,"shape"):10,(8,"foot"):1,(8,"lists"):1,
                     (10,"shape"):52,(10,"foot"):5,(10,"lists"):2}
    assert no_fit(4,A["stubgen"](4,((0,1),(1,2))),M)=="lists"
    assert no_fit(4,A["stubgen"](4,((0,1),(2,3))),M)=="shape"
    C5=tuple(sorted((min(i,(i+1)%5),max(i,(i+1)%5)) for i in range(5)))
    T=A["menu"](6,A["stubgen"](6,C5));assert any(max(k.bit_count() for k in Q)==6 for Q in T)
    right=(4,5,6,7,10,9,8,11)
    whole=H+tuple((a+12,b+12) for a,b in H)+tuple((v,w+12) for (v,k),w in zip(ports,right))
    assert not tuple(C["cyclic_cubic_cuts"](24,whole,lo=1,hi=5))
    P["setup"](24,whole,Z[:len(H)]+Z[:len(H)]+Z[len(H):])
    assert len(tuple(Q for Q,r in A["menu"](12,G).items() if Q in M))==7089
    print("PASS #946: five plus two literal 6-cut replacements; unique 12-vertex octupole; 7089 real profiles; all 75 connected smaller exclusions; no detached wire")
if __name__=="__main__":main()
