"""A488: real simultaneous exterior wiring and cyclic-cut-preserving hairs.
Same-directory A487 revision 2 -> A485 -> A480. No graph search.
"""
from itertools import permutations
from collections import deque,Counter
from pathlib import Path
from runpy import run_path
T=run_path(str(Path(__file__).with_name('t-tool-2026-bf-complement-cut-v2.py')))
P=T['P'];A=T['A']
I=tuple(range(4));C=range(2,6)
def perm(p,q):return tuple(p[j] for j in q)
def inv(p):return tuple(p.index(j) for j in I)
def odd(p):return sum(x>y for j,x in enumerate(p) for y in p[j+1:])%2
def tr(i,j):
    p=list(I);p[i],p[j]=p[j],p[i];return tuple(p)
def tri(i,j,k):
    v=list(I);v[i],v[j],v[k]=j,k,i;return tuple(v)

def word_labels(F):
    M=T['perimeter_cut_masks'](F);labels={}
    for a in C:
        U=tuple(j for j,m in enumerate(M) if m>>a&1)
        E=tuple((j,(j+1)%8) for j in range(8) if (j%2==1)!=(F[j]==a))
        cc,_,_=P['components'](E,range(len(E)))
        if a>=4:
            j,=tuple(k for k in U if k!=1 and cc[k]==cc[1])
            k,=tuple(k for k in U if k not in (0,1,j))
            labels[a]={0:2,1:3,j:4,k:5}
        else:
            u=U[0];v,=tuple(j for j in U[1:] if cc[j]==cc[u])
            w,x=(k for k in U if k not in (u,v))
            labels[a]={u:1,v:5,w:2,x:4}
    return M,labels

def target(F):
    M,L=word_labels(F)
    # S0,S1 are pinned separately. Two dummy Z wires close in the exterior.
    B={j:m for j,m in enumerate(M) if j>=2};B.update({8:48,9:48})
    R=dict(B);W=[]
    while R:
        j=min(R);m=R.pop(j);k=min(k for k,v in R.items() if v==60^m)
        R.pop(k);W.append((j,k))
    pos={j:i for i,R0 in enumerate(W) for j in R0}
    def one(a):
        if a in (2,3):
            by={v:k for k,v in L[a].items()}
            return tuple(pos[by[i]] for i in (2,4,5,1))
        by={v:k for k,v in L[a].items() if k>=2}
        return tuple(pos[j] for j in (8,by[4],by[5],9))
    Q=tuple(one(a) for a in C)
    if sum(map(odd,Q))%2:
        L[2]={k:({2:4,4:2}.get(v,v)) for k,v in L[2].items()}
        Q=tuple(one(a) for a in C)
    assert sum(map(odd,Q))%2==0 and all(set(q)==set(I) for q in Q)
    return B,tuple(W),L,Q

def register(Q):
    """Generate any tuple of position permutations of even combined sign
    using transpositions on two colours at a time; never search a graph.
    """
    assert sum(map(odd,Q))%2==0
    M=[I]*4;out=[]
    def do(a,b,i,j):
        p=tr(i,j)
        for c in (a,b):M[c-2]=perm(p,M[c-2])
        out.append(((1<<a)|(1<<b),p))
    odd_col=[c for c in C if odd(Q[c-2])]
    for a,b in zip(odd_col[::2],odd_col[1::2]):do(a,b,0,1)
    gens={(i,j,k):tri(i,j,k) for i,j,k in permutations(I,3)}
    route={I:()};bag=deque([I])
    while bag:
        m=bag.popleft()
        for w,g in gens.items():
            h=perm(g,m)
            if h not in route:route[h]=route[m]+(w,);bag.append(h)
    assert len(route)==12
    for a in C:
        b,c=tuple(j for j in C if j!=a)[:2]
        for i,j,k in route[perm(Q[a-2],inv(M[a-2]))]:
            do(a,b,i,j);do(a,c,j,k);do(a,b,i,j);do(a,c,j,k)
    assert tuple(M)==Q
    return tuple(out)

def stages(Q):
    D=tuple(p for p in permutations(I) if all(i!=p[i] for i in I))
    L=[]
    for mask,S in register(Q):
        u,v=next((u,perm(S,inv(u))) for u in D if perm(S,inv(u)) in D)
        L.extend(((mask,u),(mask,v)))
    # Two harmless stages keep final sockets away from feedback inputs.
    d=next(iter(D));L.extend(((12,d),(12,inv(d))))
    return tuple(L)

class Graph:
    def __init__(self,n=0):self.n=n;self.E={}
    def new(self):
        self.n+=1;return self.n-1
    def put(self,u,v,z):
        e=tuple(sorted((u,v)))
        assert u!=v and e not in self.E
        self.E[e]=z

def exterior(F):
    """Construct a simple cubic realization (not yet the strengthened one).
    Hat vertices H=0..4; octagon vertices 5..12 in cyclic order.
    """
    assert F in T['perimeter_words'](F[0])
    B,Q,L,obj=target(F);G=Graph(13);S=tuple(range(5,13))
    for j in range(5):G.put(j,(j+1)%5,0)  # hat not coloured
    for j in range(8):G.put(S[j],S[(j+1)%8],(1<<(j%2))|(1<<F[j]))
    l0,l3,u=(G.new() for _ in range(3));right=[G.new() for _ in I]
    G.put(1,u,3);G.put(u,S[0],48);G.put(2,S[1],48)
    G.put(u,l0,12);G.put(0,l3,12)
    G.put(l0,right[0],3);G.put(3,right[1],3);G.put(4,right[2],3);G.put(l3,right[3],3)
    for m,p in stages(obj):
        U=[G.new() for _ in I];V=[G.new() for _ in I]
        for i in I:
            G.put(right[i],U[p[i]],m);G.put(right[i],U[i],60^m);G.put(U[i],V[i],3)
        right=V
    for i,W in enumerate(Q):
        for j in W:G.put(right[i],(l0 if j==8 else l3 if j==9 else S[j]),B[j])
    pick=tuple(e for e,z in sorted(G.E.items()) if z not in (0,3) and not set(e)<=set(S))
    return G,S,pick,L

AX=((12,48),(20,40),(36,24))
def reserve(G,pick):
    """GP(n,3), with one of its inner rims per complementary-mask axis.
    Chosen edges are pairwise endpoint-distance >=3 in the reservoir.
    """
    buckets=tuple(tuple(e for e in pick if G.E[e] in a) for a in AX)
    n=3*max(6,6*max(map(len,buckets))+6);m=n//3;start=G.n
    u=lambda i:start+i%n
    v=lambda i:start+n+i%n
    G.n+=2*n
    for i in range(n):
        G.put(u(i),v(i),3)
        G.put(u(i),u(i+1),AX[0][i%2])
    maps={}
    for k,ax in enumerate(AX):
        assert m%2==0
        for i in range(m):G.put(v(k+3*i),v(k+3*((i+1)%m)),ax[i%2])
        for j,e in enumerate(buckets[k]):
            i=6*j+ax.index(60^G.E[e])
            maps[e]=tuple(sorted((v(k+3*i),v(k+3*(i+1)))))
    assert len(maps)==len(pick)
    return start,n,maps

def hair(G,e,f):
    """Splice complementary non-Y edges through one real shared Y edge."""
    z=G.E.pop(e);w=G.E.pop(f)
    assert z^w==60 and not (z&w) and not (z&3 or w&3)
    v0,v1=G.new(),G.new()
    for i,v in enumerate((v0,v1)):
        G.put(e[i],v,z);G.put(f[i],v,w)
    G.put(v0,v1,3)
    return v0,v1

def geometry(G):
    """A480-compatible incidence tables, linear in size except sorting."""
    E=tuple(sorted(G.E));H=tuple(range(5));hs=set(H)
    hat=tuple(tuple(sorted((i,(i+1)%5))) for i in H)
    assert {e for e in E if set(e)<=hs}==set(hat)
    L=tuple(e for e in E if e not in hat)
    I=[[] for _ in range(G.n)]
    for k,(u,v) in enumerate(L):
        I[u].append(k);I[v].append(k)
    assert all(len(I[v])==(1 if v in hs else 3) for v in range(G.n))
    R=tuple(tuple(I[v]) for v in range(5,G.n))
    J=[[] for e in L]
    for Q in R:
        for i in Q:J[i].extend(j for j in Q if j!=i)
    return dict(E=E,H=H,L=L,I=R,P=tuple(I[v][0] for v in H),
                J=tuple(tuple(j) for j in J),hat=hat)

def build(F,harden=True):
    G,S,J,L=exterior(tuple(F))
    core=G.n
    if harden:
        r,n,M=reserve(G,J)
        X={e:hair(G,e,k) for e,k in M.items()}
    else:r=n=0;M={};X={}
    B=geometry(G)
    Z=tuple(G.E[e] for e in B['L'])
    A['check'](B,Z)
    return dict(B=B,A=Z,ring=S,labels=L,G=G,base=core,reserve=(r,n),splices=X,picked=M)

def test_routes(R):
    B,Z,S=R['B'],R['A'],R['ring']
    assert tuple(Z[i] for i in B['P'])==P['AB']
    D=T['cycles'](B,Z);assert len(D)==1
    k,=D;U,V=D[k];assert len(U)==8 and set(V)==set(S)
    F=P['changed'](B,Z,((3,U),));W=T['route_table'](B,Z);Y=T['route_table'](B,F)
    for a in (4,5):
        assert W[0,a][2][0]==1 and Y[0,a][2][0]==3
    for a in (2,3):
        assert W[0,a][0][0] in (1,3) and Y[0,a][0][0]==4
    assert W[0,4][2][1]==W[0,5][2][1]
    # There is only this Y cycle. Neither phase exits by the simultaneous
    # disjoint beta/gamma gate or its [35] companion.
    assert T['exit_certificate'](B,Z,W) is None and T['exit_certificate'](B,F,Y) is None
    return len(B['E'])*2//3
