"""Cold check #933. Optional data folder holds the eight public graph6 files."""
from pathlib import Path
from runpy import run_path
from hashlib import sha256
from collections import defaultdict,Counter
from itertools import combinations
A456="t-tool-2026-bf-five-singletons.py"
DIGEST={"10":"7aec0fba73c081d7eebc551fc46b2484e73e58b2d36718dee105dbb6226e76aa","20":"bc4a5311866b07e405f3eddbbcb5a1d0db87abb0116a756a93ac5a6b24600c7d","22":"587edeb6396ebbfc8f979c8cd4be0e9130a45a7c7d080d27f24582cc3ce8f693","24":"4199c7f6ae3e473271befa1b9499a3363bf5b09cd779681f4ff6852df02f57bf","26":"96758495087f2696b40a0d040fbdaa879b1513ceaee19595d2749404e86c2357","28":"986897334d1a60bba25288f075a3f6d87f849a4fa6ce3ed0851e03cb72064c6e","30":"6703b8ff605bdc540c09351d79166ecfb060f3b185a592cc4a67c888ea71aae8","32":"61e53e44874ad3e101fb5f6419ea4e2fcf3fc8c10f75f152190dd82fd97fe25a"}
def graph6(raw):
    raw=raw.removeprefix(b'>>graph6<<'); n=raw[0]-63; assert 0<n<63
    x=[j-63 for j in raw[1:]]; assert len(x)==(n*(n-1)//2+5)//6 and all(0<=v<64 for v in x)
    es=[];i=0
    for u in range(n):
        for v in range(u):
            if x[i//6]>>(5-i%6)&1:es.append((v,u))
            i+=1
    assert len(es)==3*n//2
    return n,es
def cycles5(E):
    adj=defaultdict(set)
    for u,v in E:adj[u].add(v);adj[v].add(u)
    def go(s,seq):
        if len(seq)==5:
            if s in adj[seq[-1]] and seq[1]<seq[-1]:yield tuple(seq)
            return
        for v in sorted(adj[seq[-1]]):
            if v>s and v not in seq:yield from go(s,seq+[v])
    for s in sorted(adj):yield from go(s,[s])
def pole(G,cyc,i):
    vv=sorted(set(v for e in G for v in e)-set(cyc))
    dd={v:i for i,v in enumerate(vv)}
    ee=[(dd[u],dd[v]) for u,v in G if u in dd and v in dd]
    pts=[dd[next(v for a,b in G for u,v in [(a,b),(b,a)] if u==cyc[(i+2*j)%5] and v in dd)] for j in range(5)]
    n=len(vv)
    return n,ee+[(v,n+i) for i,v in enumerate(pts)]

def exact(E,n):
    nv=len(E); assert nv>4
    inc=defaultdict(list)
    for i,(u,v) in enumerate(E):
        inc[u].append(i); inc[v].append(i)
    assert max(map(len,inc.values()))==3
    near=[[] for _ in E]
    for vals in inc.values():
        for i in vals: near[i].extend(j for j in vals if j!=i)
    assert all(len(set(q))==len(q) for q in near)
    c=[-1]*nv; a=[7]*nv
    pts=[1,2,0,0,0]
    def restrict(i,k):
        if not(a[i]>>k&1):return False
        c[i]=k
        f=7^(1<<k)
        for j in near[i]:
            a[j]&=f
    for i,k in zip(range(nv-5,nv),pts):
        if restrict(i,k)==False:return
    def visit(U):
        changes=[];forced=[]
        def back():
            for i in forced:c[i]=-1
            for i,z in reversed(changes):a[i]=z
        while True:
            if not U:
                yield tuple(c);back();return
            pri=None; best=9
            for i in U:
                if a[i]==0:back();return
                t=a[i].bit_count()
                if t<best:
                    pri=i;best=t
                    if best==1:break
            m=a[pri]
            if best!=1:break
            U.remove(pri);c[pri]=m.bit_length()-1;forced.append(pri)
            for j in near[pri]:
                b=a[j]&~m
                if a[j]!=b:changes.append((j,a[j]));a[j]=b
        U.remove(pri)
        while m:
            z=m&-m;m^=z
            c[pri]=z.bit_length()-1
            dif=[]
            for j in near[pri]:
                b=a[j]&~z
                if a[j]!=b:dif.append((j,a[j]));a[j]=b
            yield from visit(U.copy())
            for i,b in dif:a[i]=b
        c[pri]=-1;back()
    yield from visit(list(range(nv-5)))

def edge_colours(E,n,pre):
    """Independent direct CSP enumerator for ordinary proper 3 edge-colours."""
    con=[tuple(j for j,b in enumerate(E) if j!=i and
               any(x<n and x in b for x in e)) for i,e in enumerate(E)]
    def rec(c):
        X=[]
        for i,x in enumerate(c):
            if x==-1:
                x={0,1,2}-{c[j] for j in con[i]}
                if not x:return
                X.append((len(x),-len(con[i]),i,sorted(x)))
        if not X:yield c;return
        _,_,j,opts=min(X)
        for x in opts:yield from rec(c[:j]+(x,)+c[j+1:])
    yield from rec(tuple(pre))

def graph(n,E):
    return E+[(n+i,n+(i+2)%5) for i in range(5)]

def structural(n,E):
    F=graph(n,E)
    def parts(skip):
        adj=[set() for _ in range(n+5)]
        for i,(u,v) in enumerate(F):
            if i not in skip:adj[u].add(v);adj[v].add(u)
        W=set(range(n+5)); out=[]
        while W:
            s=min(W);W.remove(s);todo=[s]
            for u in todo:
                for v in adj[u]:
                    if v in W:W.remove(v);todo.append(v)
            out.append((len(todo),sum(len(adj[u]) for u in todo)//2))
        return out
    assert len({frozenset(e) for e in F})==len(F)
    assert len(parts(set()))==1
    assert all(len(parts({i}))==1 for i in range(len(F)))
    adj=[set() for _ in range(n+5)]
    for u,v in F:adj[u].add(v);adj[v].add(u)
    assert all(len(x)==3 for x in adj)
    assert all(not(adj[u]&adj[v]) for u,v in F)
    assert all(len(adj[u]&adj[v])<2 for u,v in combinations(range(n+5),2))
    preset=[-1]*len(F)
    for j,i in enumerate(i for i,x in enumerate(F) if n in x):preset[i]=j
    assert next(edge_colours(F,n+5,preset),None) is None
    return parts

def verify_cover(n,E,X):
    F=graph(n,E); add=F[len(E):]; full=list(X)+[0]*5
    for r in range(6):
        need={n+i for i in range(5) if not X[-5+i]>>r&1}
        opts=[]
        for q in combinations(range(5),len(need)//2):
            a=[v for i in q for v in add[i]]
            if len(a)==len(set(a)) and set(a)==need:opts.append(q)
        assert len(opts)==1
        for j in opts[0]:full[len(E)+j]|=1<<r
    assert all(x.bit_count()==2 for x in full)
    for v in range(n+5):
        a=[x for e,x in zip(F,full) if v in e]
        assert len(a)==3 and (a[0]|a[1]|a[2])==63


from itertools import combinations
def cyclic_cut(G,order,cut,nontriv=False):
    full=(1<<order)-1
    Adj=[0]*order
    for u,v in G:Adj[u]|=1<<v;Adj[v]|=1<<u
    for R in combinations(G,cut):
        change={}
        for u,v in R:
            change[u]=change.get(u,Adj[u])^(1<<v)
            change[v]=change.get(v,Adj[v])^(1<<u)
        un=full;cnt=0
        while un:
            todo=un&-un;un^=todo;vs=0;num=0;weight=0
            while todo:
                b=todo&-todo;todo^=b;u=b.bit_length()-1;num+=1
                q=change.get(u,Adj[u]);ll=q&un
                todo|=ll;un^=ll;weight+=q.bit_count();vs|=b
            if weight>=2*num and (not nontriv or num>5):
                cnt+=1
            if cnt==2:return R
    return None

CASES = (
 (24,1,b'W?GY@COO?C?A@??Bo@A?D?G??CH??G@_A??G???{O??AG?@',(2,4,22,23,7),
  {6:1},True,'open',((6,7),(3,8),(5,12),(2,18),(0,22))),
 (26,4,b'Y??Y?aO??CCA_?OCg?@A@_A???GOC?@_CG?C?@?H??G?@?B@?G??o??_',(1,6,25,24,14),
  {2:2},False,'open',((4,5),(3,8),(6,10),(1,13),(2,15))),
 (32,459,b'_??W@E??GC?B????O@??aCG???y?A@O?A?A????iC??C?_?P??????OaG??????XA?_?????@G?E??????_K',
  (4,19,25,29,28),{6:2},False,'tail',((3,5),(13,15),(2,19),(0,20),(1,22))),
 (32,2502,b'_?gW@eO?GCCAP????@??@_?GA?A????AC?O???OG?I???ACO?C????O_?OA????X????O??E?G?O??O??W?C',
  (18,19,25,28,29),None,None,'tail',((6,7),(8,9),(2,11),(5,12),(0,16))),
)
EXPECTED={10:(1,12,0,0),20:(1,1,0,0),22:(2,12,0,0),24:(2,12,0,0),
          26:(10,76,0,0),28:(75,560,0,0),30:(509,3720,0,90),32:(2953,21300,2,1566)}

def compact(a,path):
    for t,expected in EXPECTED.items():
        fn=path/f'Generated_graphs.{t}.05.sn.cyc5.g6'
        data=fn.read_bytes()
        assert sha256(data).hexdigest()==DIGEST[str(t)]
        Gs=data.strip().splitlines()
        cnt=Counter()
        for j,raw in enumerate(Gs,1):
            g,G=graph6(raw);assert g==t
            for C in cycles5(G):
                n,E=pole(G,C,0);I=a['incidence'](n,E);out=None;S=[]
                for c in exact(E,n):
                    S.append(c);d=c
                    for i in range(5):
                        zz=a['close_tail'](n,E,d,i,allow_cycles=False,I=I)
                        if zz['rows'] is not None:
                            lab=a['star_labels'](n,E,zz['rows'],I)
                            verify_cover(n,E,lab);out='open';break
                        d=a['step'](n,E,d,i,I)
                    if out:break
                if not S:cnt['light']+=1;continue
                if not out:
                    L=a['seed_layers'](n,E,S,I)
                    res=a['solve'](n,E,L,I=I);assert res and res['method']=='tail'
                    verify_cover(n,E,res['labels']);out='tail'
                    assert (t,j,raw,C) in {(cc[0],cc[1],cc[2],cc[3]) for cc in CASES}
                cnt[out]+=1
        got=(len(Gs),cnt['open'],cnt['tail'],cnt['light'])
        assert got==expected,(t,got,expected)
        print('census:',t,got,flush=True)

def main(data=None):
    a=run_path(str(Path(__file__).with_name(A456)))
    for t,j,raw,C,mono,C5,method,noncut in CASES:
        k,G=graph6(raw);n,E=pole(G,C,0)
        assert k==t and len(C)==5 and C in list(cycles5(G))
        parts=structural(n,E)
        assert all(cyclic_cut(G,t,k) is None for k in range(1,5))
        assert len(noncut)==5 and set(noncut)<=set(G)
        adj=[set() for _ in range(t)]
        for u,v in G:
            if (u,v) not in noncut:adj[u].add(v);adj[v].add(u)
        pending=set(range(t)); shores=[]
        while pending:
            u=min(pending);pending.remove(u);Q=[u]
            for v in Q:
                for w in adj[v]&pending:pending.remove(w);Q.append(w)
            shores.append((len(Q),sum(len(adj[v]) for v in Q)//2))
        assert sum(e>=v and v>5 for v,e in shores)>=2, (t,j,shores)
        S=tuple(exact(E,n))
        # Independent exact seed enumeration (first fibre)
        assert set(S)==set(edge_colours(E,n,(-1,)*(len(E)-5)+(1,2,0,0,0)))
        I=a['incidence'](n,E);L=a['seed_layers'](n,E,S,I)
        assert all(len(x)==len(S) for x in L)
        h=a['monodromy'](n,E,L,I)
        if mono is not None: assert h==mono
        if C5 is not None: assert bool(a['matching_cycle'](L))==C5
        sol=a['solve'](n,E,L,I=I)
        assert sol and sol['method']==method
        verify_cover(n,E,sol['labels'])
        if method=='tail':
            assert len(S)==12 and len(sol['closed_switches'])==1 and len(sol['closed_switches'][0])==6
            for i,Z in enumerate(L):
                for z in Z:
                    rr=a['close_tail'](n,E,z,i,allow_cycles=False,I=I)
                    assert rr['rows'] is None
        print('true control',t,j,'fibre',len(S), 'cycles',dict(sorted(h.items())), method,
              'closed switches',sol['closed_switches'],flush=True)
    print('cold controls pass',flush=True)
    if data is not None:compact(a,Path(data))

if __name__=='__main__':
    import sys
    main(sys.argv[1] if len(sys.argv)>1 else None)
