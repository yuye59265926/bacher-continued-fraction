"""A468: real six-pole BF rows, Petersen boundary and bridgeless surgery.
Standard library. Profile = sorted six actual port masks, not a marginal.
"""
from itertools import combinations, combinations_with_replacement, permutations
from collections import defaultdict, Counter

def stubs(n,H,ports=None):
    d=Counter(v for e in H for v in e)
    if ports is None:ports=tuple(v for v in range(n) for _ in range(3-d[v]))
    if len(ports)!=6 or any(d[v]+ports.count(v)!=3 for v in range(n)):
        raise ValueError("wrong six-pole")
    return tuple(H)+tuple((v,n+i) for i,v in enumerate(ports))

def matchings(n,E):
    """A leaf-leaf edge is a two-port wire, optional in each local matching."""
    E=tuple(E);I=[[] for _ in range(n)];wire=[]
    for j,(u,v) in enumerate(E):
        if not 0<=min(u,v)<max(u,v)<n+6:raise ValueError("bad edge")
        U=(u<n)+(v<n)
        if U==0:wire.append(j)
        if u<n:I[u].append(j)
        if v<n:I[v].append(j)
    l=[v for e in E for v in e if v>=n]
    if list(map(len,I))!=[3]*n or sorted(l)!=list(range(n,n+6)):
        raise ValueError("not an ordered six-pole")
    def go(T,Q):
        if not T:
            yield Q;return
        v=(T&-T).bit_length()-1;T^=1<<v
        for j in I[v]:
            a,b=E[j];u=a+b-v
            if u>=n:yield from go(T,Q|(1<<j))
            elif T>>u&1:yield from go(T^(1<<u),Q|(1<<j))
    for R in go((1<<n)-1,0):
        for x in range(1<<len(wire)):
            S=R|sum((x>>i&1)<<j for i,j in enumerate(wire))
            A=0
            for j,(u,v) in enumerate(E):
                if S>>j&1:
                    if u>=n:A|=1<<(u-n)
                    if v>=n:A|=1<<(v-n)
            yield S,A

def real_menu(n,E):
    F=tuple(matchings(n,E))
    m=len(E);mask=(1<<m)-1;H=defaultdict(dict)
    for (a,x),(b,y),(c,z) in combinations_with_replacement(F,3):
        if a&b&c:continue
        D=(mask^(a|b|c), (a&b)|(a&c)|(b&c))
        Q=tuple(sorted((x,y,z)))
        H[D].setdefault(Q,(a,b,c))
    A={}
    for (a,b),X in H.items():
        for P,R in X.items():
            for Q,S in H.get((b,a),{}).items():
                T=tuple(sorted(P+Q))
                if T not in A:A[T]=R+S
    return A

def verify(n,E,P,R):
    if len(R)!=6:return False
    H=dict(matchings(n,E))
    return all(r in H for r in R) and tuple(sorted(H[r] for r in R))==P and all(
                 sum(r>>j&1 for r in R)==2 for j in range(len(E)))

def relabel(P,pi):
    return tuple(sorted(sum(((a>>j)&1)<<k for j,k in enumerate(pi)) for a in P))

def petersen():
    """Ports 01,23 / 02,13 / 03,12: the three true opposite-edge pairs."""
    H=[];S=[]
    for i,(a,b) in enumerate(((0,1),(2,3),(0,2),(1,3),(0,3),(1,2)),4):
        H.extend(((a,i),(b,i)));S.append(i)
    return 10,stubs(10,H,tuple(S))

def prescribed():
    """All degree-two loopless boundary multigraphs on the fixed six ports."""
    P=tuple(sorted((1<<i)|(1<<j) for i,j in combinations(range(6),2)))
    return frozenset(x for x in combinations_with_replacement(P,6)
                     if all(sum(j>>i&1 for j in x)==2 for i in range(6)))

def connected(n,E,removed=None):
    if n<=0:return frozenset()
    A=[[] for _ in range(n)]
    for j,(u,v) in enumerate(E):
        if j==removed:continue
        A[u].append(v);A[v].append(u)
    V={0};X=[0]
    for u in X:
        for v in A[u]:
            if v not in V:V.add(v);X.append(v)
    return frozenset(V)

def tripod_split(n,H,ports):
    """Choose two proper stars for a connected exterior, retaining real feet.
    H is its internal simple graph and ports is the ordered attachment list.
    Returns None if there is a real old bridge with no exterior terminal on
    one shore, or if no simple split works; does not keep girth by decree.
    """
    if len(ports)!=6 or any(not 0<=v<n for v in ports):raise ValueError("bad feet")
    if len(set(H))!=len(H) or any(not 0<=u<v<n for u,v in H):
        raise ValueError("simple sorted exterior required")
    if len(connected(n,H))!=n:raise ValueError("connected exterior required")
    d=Counter(v for e in H for v in e)
    if any(d[v]+ports.count(v)!=3 for v in range(n)):raise ValueError("not cubic with stubs")
    bad=set()
    for e in range(len(H)):
        V=connected(n,H,e)
        if len(V)==n:continue
        x=sum(1<<i for i,v in enumerate(ports) if v in V)
        if x in (0,63):return None
        if x.bit_count()==3:bad.add(min(x,x^63))
    assert len(bad)<=1
    for X in combinations(range(6),3):
        x=sum(1<<i for i in X);y=63^x
        if x>y or x in bad:continue
        j=tuple(i for i in range(6) if y>>i&1)
        if len({ports[i] for i in X})<3 or len({ports[i] for i in j})<3:continue
        return {"parts":(X,j),"forbidden":tuple(sorted(bad)),
                "graph":tuple(H)+tuple((v,n+(i not in X)) for i,v in enumerate(ports))}
    return None

def connected_catalogue():
    """Unlabelled connected simple girth≥5 internal graphs at 4,6,8 vertices."""
    def path(n):return [(j,j+1) for j in range(n-1)]
    def cyc(n):return path(n)+[(0,n-1)]
    def theta(L,attach=None):
        J=[];n=2;mid=[]
        for k,l in enumerate(L):
            a=0
            for j in range(l-1):
                J.append(tuple(sorted((a,n))))
                if attach==(k,j):mid.append(n)
                a=n;n+=1
            J.append(tuple(sorted((a,1))))
        if mid:J.append((mid[0],n));n+=1
        return n,J
    I=[("P4",4,path(4)),("claw",4,[(0,i) for i in (1,2,3)]),
       ("C6",6,cyc(6)),("C5+leaf",6,cyc(5)+[(0,5)])]
    for L in ((1,4,4),(2,3,4),(3,3,3)):
        n,E=theta(L);I.append(("theta"+str(L),n,E))
    for x in ((0,0),(1,0)):
        n,E=theta((2,3,3),x);I.append(("theta(2,3,3)+leaf"+str(x),n,E))
    return tuple((name,n,stubs(n,H)) for name,n,H in I)
