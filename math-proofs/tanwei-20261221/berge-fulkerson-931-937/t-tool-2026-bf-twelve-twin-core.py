"""A469: finite signed twin cores and exact real matching menus on six/eight ports.
Standard library. Assumptions and completeness are for the enumerated templates,
not arbitrary multipole surgery. Vertex and port order are physical.
"""
from itertools import permutations,combinations,combinations_with_replacement,product
from collections import Counter,defaultdict

def con(V,E):
 if not V:return False
 a=min(V);U=[a];S={a}
 for a in U:
  for u,v,*_ in E:
   if a in (u,v):
    w=u+v-a
    if w not in S:S.add(w);U.append(w)
 return S==set(V)
def lexM(V):
 if not V:yield ();return
 a,*W=V
 for b in W:
  for K in lexM(tuple(w for w in W if w!=b)):
   yield ((a,b),)+K
def compositions(k,m):
 if m==1:yield (k,);return
 for a in range(k+1):
  for u in compositions(k-a,m-1):yield (a,)+u
def body(A,L):
 n=1+max(max(u,v) for u,v,k in A);H=[];P=[];tags=[]
 for (u,v,k),a in zip(A,L):
  for _ in range(a-1):
   H.append(tuple(sorted((u,n))));P.append((n,k));tags.append(k);u=n;n+=1
  H.append(tuple(sorted((u,v))));tags.append(k)
 if len(set(H))!=len(H):return
 N=[set() for i in range(n)]
 for u,v in H:N[u].add(v);N[v].add(u)
 if any(N[u]&N[v] for u,v in H) or any(len(N[u]&N[v])>1 for u,v in combinations(range(n),2)):return
 return n,tuple(H),tuple(P),tuple(tags)
def biparity(A,L):
 for k in range(3):
  H={i for i,(u,v,l) in enumerate(A) if l!=k}
  while H:
   j=min(H);q=[j];H.remove(j)
   for j in q:
    a,b,_=A[j]
    for h in tuple(H):
     if a in A[h][:2] or b in A[h][:2]:q.append(h);H.remove(h)
   if sum(L[j] for j in q)%2:return False
 return True
def twist(V,A,L):
 z={0:0};T=[0]
 for u in T:
  for (a,b,j),l in zip(A,L):
   if u not in (a,b):continue
   v=a+b-u;k=z[u]^(1-l%2)
   if v not in z:z[v]=k;T.append(v)
   elif z[v]!=k:return True
 return False
def aut(n,A):
 pA={a:k for k,a in enumerate(A)};aut=[]
 for u in permutations(range(n)):
  for p in permutations(range(3)):
   H=tuple((*sorted((u[a],u[b])),p[k]) for a,b,k in A)
   if all(a in pA for a in H):aut.append(tuple(pA[a] for a in H))
 return aut
def model(n):
 V=tuple(range(n));seen=set();PM=tuple(lexM(V));st=set()
 for R in combinations_with_replacement(PM,3):
  A=tuple((u,v,j) for j,Q in enumerate(R) for u,v in Q)
  if A in seen or not con(V,A):continue
  yield A
  for u in permutations(V):
   for p in permutations(range(3)):
    J=tuple(sorted((tuple(sorted((u[a],u[b]))) for a,b in R[j])) for j in p)
    seen.add(tuple((a,b,k) for k,Q in enumerate(J) for a,b in Q))
def norm(A,L,U):
 return min(tuple(L[j] for j in p) for p in U)
def data(n):
 return tuple(model(n))
def ext(n,H,P):
 E=tuple(H)+tuple((v,n+i) for i,(v,k) in enumerate(P))
 N=[set() for _ in E];I=[[] for _ in range(n)]
 for j,e in enumerate(E):
  for u in e:
   if u<n:I[u].append(j)
 for R in I:
  assert len(R)==3
  for j in R:N[j].update(set(R)-{j})
 F=[-1]*len(H)+[k for _,k in P]
 if any(F[a]>=0 and F[a]==F[b] for a,R in enumerate(N) for b in R):return None
 def go():
  best=None; J=None
  for j,k in enumerate(F):
   if k>=0:continue
   T={0,1,2}-{F[j0] for j0 in N[j]}
   if not T:return None
   if best is None or len(T)<len(best):best=T;J=j
  if J is None:return tuple(F)
  for k in sorted(best):
   F[J]=k;Q=go();F[J]=-1
   if Q:return Q
  return None
 return go()
def enum(n,s):
 counts=[];certs=[]
 for A in data(n):
  U=aut(n,A);X=Counter()
  for l in compositions(s,len(A)):
   L=tuple(x+1 for x in l)
   if L!=norm(A,L,U):continue
   bd=body(A,L)
   if bd is None or not biparity(A,L):continue
   if not twist(range(n),A,L):X['balanced']+=1;continue
   X['unbalanced']+=1
   n1,H,P,tags=bd
   Q=ext(n1,H,P)
   if Q:
    X['ext']+=1;certs.append((A,L,Q))
   else:
    X['lock']+=1;certs.append((A,L,None))
  if X:counts.append((A,X))
 return counts,certs

def gen(n,E,p):
 I=[[] for _ in range(n)];wire=[]
 for j,(a,b) in enumerate(E):
  if a>=n:wire.append(j)
  else:
   I[a].append(j)
   if b<n:I[b].append(j)
 pm=[sum(1<<(v-n) for v in e if v>=n) for e in E]
 def go(S,x,p0):
  if not S:
   for m in range(1<<len(wire)):
    F=tuple(j for i,j in enumerate(wire) if m>>i&1)
    yield x|sum(1<<j for j in F),p0|sum(pm[j] for j in F)
   return
  b=S&-S;i=b.bit_length()-1;S-=b
  for j in I[i]:
   v=E[j][0]+E[j][1]-i
   if v>=n:yield from go(S,x|(1<<j),p0|pm[j])
   elif S>>v&1:yield from go(S^(1<<v),x|(1<<j),p0)
 return tuple(go((1<<n)-1,0,0))
def menu(n,E,p=8):
 F=gen(n,E,p);X=defaultdict(dict);U=(1<<len(E))-1
 for (a,x),(b,y),(c,z) in combinations_with_replacement(F,3):
  if a&b&c:continue
  s=U^(a|b|c);d=(a&b)|(b&c)|(a&c)
  X[s,d].setdefault(tuple(sorted((x,y,z))),(a,b,c))
 R={}
 for (a,b),V in X.items():
  for p,A in V.items():
   for q,B in X.get((b,a),{}).items():R.setdefault(tuple(sorted(p+q)),A+B)
 return R
def stubgen(n,G,ports=None):
 if ports is None:
  ct=Counter(v for e in G for v in e);ports=tuple(v for v in range(n) for _ in range(3-ct[v]))
 return tuple(G)+tuple((v,n+i) for i,v in enumerate(ports))

def renumber(P,pi):
 return tuple(sorted(sum(((a>>j)&1)<<k for j,k in enumerate(pi)) for a in P))

def wire_allow(F,s,k,profiles):
 """If a tied s,k wire were separate, the residual must allow all its own profiles here."""
 T=tuple(i for i in range(8) if i not in (s,k));U=(1<<s)|(1<<k);A=set()
 for P in profiles:
  R=tuple(sum(1<<T[j] for j in range(6) if v>>j&1) for v in P)
  if all(tuple(sorted(x|(U if j in I else 0) for j,x in enumerate(R))) in F
         for I in combinations(range(6),2)):A.add(P)
 return frozenset(A)

def switches(P):
 for i,j in combinations(range(6),2):
  a,b=P[i],P[j]
  if a&b:continue
  A=tuple(1<<k for k in range(6) if a>>k&1);B=tuple(1<<k for k in range(6) if b>>k&1)
  Q=tuple(v for k,v in enumerate(P) if k not in (i,j))
  yield i,j,frozenset(tuple(sorted(Q+(A[0]|B[t],A[1]|B[t^1]))) for t in (0,1))

def prune_wire(S):
 """Greatest weak closed subset for the two-row cross switches."""
 S=frozenset(S);certs=[]
 while True:
  bad={}
  for P in sorted(S):
   x=next(((i,j,Q) for i,j,Q in switches(P) if not Q&S),None)
   if x is not None:bad[P]=x
  if not bad:return S,tuple(certs)
  certs.append(bad);S=S-bad.keys()

def twin_labels(n,H,P,T):
 """Genuine BF labels with the paired boundary whenever all pair-cycles are even."""
 G=list(H);Z=[0]*len(G)
 for k in range(3):
    S={e for e,t in enumerate(T) if t!=k}
    while S:
       j=min(S);u=G[j][0];x=0
       while True:
          S.remove(j);Z[j]|=1<<(2*k+x);x^=1
          a,b=G[j];u=a+b-u
          R=tuple(e for e in S if u in G[e])
          if not R:
             if x:raise ValueError("odd physical twin pair cycle")
             break
          j,=R
 for j,(v,k) in enumerate(P):
    G.append((v,n+j));Z.append(3<<(2*k))
 return tuple(G),tuple(Z)
