"""Cold check #932, needs A455 only, Python 3.10+ standard library."""
from pathlib import Path
from runpy import run_path
from itertools import combinations, permutations, product

A455 = "t-tool-2026-bf-kempe-palette-routing.py"

E_NEG = [(0,1),(0,2),(3,4),(1,3),(2,4),(8,10),(9,11),(5,6),(10,12),
         (5,10),(6,7),(8,11),(6,11),(9,12),(7,12),(3,8),(2,5),
         (0,13),(1,14),(7,15),(4,16),(9,17)]
C_NEG = (0,2,2,1,1,2,2,2,0,1,1,1,0,1,2,0,0,1,2,0,0,0)

E_POS = [(0,2),(0,3),(1,5),(3,7),(4,5),(4,6),(4,7),(5,9),(6,10),
         (7,11),(8,9),(8,10),(8,11),(9,13),(10,14),(11,15),(12,13),
         (12,14),(12,15),(13,17),(14,18),(15,19),(16,17),(16,18),(16,19),
         (1,17),(2,19),(3,18),(21,22),(20,22),(1,20),(6,21),
         (2,23),(0,24),(20,25),(22,26),(21,27)]
C_POS = (0,1,2,0,0,1,2,1,0,1,0,1,2,2,2,0,0,1,2,1,0,1,2,1,0,
         0,2,2,1,2,1,2,1,2,0,0,0)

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

def words(ends):
    for k in range(3):
        for pr in permutations(range(k)):
            for bits in product(range(2),repeat=k):
                pp=[(2*k,0)]+[(2*i+1,2*i+2) for i in range(k-1)]+[(2*k+2,2*k-1)] if k else [(0,2)]
                qq=[(2*k+1,2*pr[0]+bits[0])]+[(2*pr[i]+1-bits[i],2*pr[i+1]+bits[i+1]) for i in range(k-1)]+[(2*pr[-1]+1-bits[-1],2*k+4)] if k else [(1,4)]
                E=pp+qq
                yield k,ends(E,range(len(E)),{2*k+i for i in (0,1,2,4)})[0][2*k]-2*k

def main():
    a=run_path(str(Path(__file__).with_name(A455)))
    wit=a["witness"]; restore=a["two_track_restore"]
    neg_cut=structural(13,E_NEG);pos_cut=structural(23,E_POS)
    for cut, E in [(neg_cut,E_NEG),(pos_cut,E_POS)]:
        nn=len(E)+5
        w=next(Z for Z in combinations(range(nn),4)
               if sum(e>=v for v,e in cut(set(Z)))>=2)
        print("explicit cyclic four-cut",len(E),w)
    dist=[[],[],[]]
    for k,p in words(a["endpoint_partners"]):dist[k].append(p)
    assert [sorted(x) for x in dist]==[[2],[1,4],[1,1,1,2,2,4,4,4]]
    neg=restore(13,E_NEG,C_NEG)
    assert neg["base_pairing"]==(2,4,0,1) and not neg["witness"]
    for pivot in range(3):
        for choice in (False,True):
            assert wit(13,E_NEG,tuple((c-pivot)%3 for c in C_NEG),allow_cycles=choice) is None
    all_seeds=list(edge_colours(E_NEG,13,(-1,)*(len(E_NEG)-5)+(1,2,0,0,0)))
    assert len(all_seeds)==2
    # The negative control is NOT a graph obstruction; a different seed works.
    res=restore(13,E_NEG,next(s for s in all_seeds if s!=C_NEG))
    assert res["witness"]
    verify_cover(13,E_NEG,res["witness"][1])
    no=restore(23,E_POS,C_POS,allow_cycles=False)
    yes=restore(23,E_POS,C_POS,allow_cycles=True)
    assert no["base_pairing"]==(2,4,0,1) and not no["witness"]
    assert (yes["closed"],yes["kept"],yes["tested"])==(2,2,2)
    assert yes["witness"][2]==(1,)
    assert wit(23,E_POS,C_POS,allow_cycles=False) is None
    w=wit(23,E_POS,C_POS,allow_cycles=True)
    assert w and restore(23,E_POS,C_POS,prune=False)["witness"]
    verify_cover(23,E_POS,w[1]);verify_cover(23,E_POS,yes["witness"][1])
    for n,E,C in ((13,E_NEG,C_NEG),(23,E_POS,C_POS)):
        p=next(set(F) for i,j,F in a["port_pairing"](n,E,C,1) if i==n)
        q=next(set(F) for i,j,F in a["port_pairing"](n,E,C,2) if i==n+1)
        assert len(p&q)==(2 if n==13 else 5)
    print("signed overlaps k=0,1,2: stable = 1/1, 0/2, 2/8")
    print("18 vertices: all three fixed-seed palettes fail, alternate seed valid")
    print("28 vertices: all four open paths alone fail; one real closed circuit repairs")
    print("cold proof-controls pass")

if __name__=="__main__":main()
