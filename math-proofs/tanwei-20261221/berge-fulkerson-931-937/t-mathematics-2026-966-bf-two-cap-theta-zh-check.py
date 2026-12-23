"""#966 direct replay plus an independent row-matching/core and labelled switch check."""
from collections import Counter
from functools import lru_cache
from itertools import combinations,product
from pathlib import Path
from runpy import run_path
import sys
T=run_path(str(Path(__file__).with_name('t-tool-2026-bf-two-cap-theta.py')))

def alt_states():
    """Independent from even-row encoding: introduce fresh labels at legs."""
    C=set()
    def go(V,k,par):
        if len(V)==6:
            if not par:
                R=tuple(sorted(sum(1<<j for j,(a,b) in enumerate(V) if c in (a,b)) for c in range(6)))
                C.add(R)
            return
        for a,b in combinations(range(min(k+2,6)),2):
            if b>=k and a>k or b>k and a!=k:continue
            m=max(k,b+1)
            go(V+((a,b),),m,par^(1<<a)^(1<<b))
    go((),0,0)
    return C

THETA=((0,1),(0,2),(2,3),(3,4),(4,1),(0,5),(5,6),(6,7),(7,1))
@lru_cache(None)
def matching(V):
    if not V:return ((),)
    q=V&-V
    L=[]
    for i,(a,b) in enumerate(THETA):
        m=(1<<a)|(1<<b)
        if m&q and m&V==m:L.extend(((i,)+E) for E in matching(V^m))
    return tuple(L)

def can_cover(F):
    names=[matching(255^(s<<2)) for s in F];names.sort(key=len)
    W=[0]*9
    def go(i):
        if i==6:return W==[2]*9
        for E in names[i]:
            if any(W[e]==2 for e in E):continue
            for e in E:W[e]+=1
            if go(i+1):return True
            for e in E:W[e]-=1
        return False
    return go(0)

def path_by_masks(U):
    r=[]
    for l,m in product(T['MASKS'],repeat=2):
        if l&m or (l|m)&U[1] or l&U[0] or m&U[2]:continue
        r.append((63^l^U[0],63^m^U[2]))
    return sorted(r)

def check_fibers(S):
    assert set(S.S)==alt_states()
    assert len(S.S)==701
    mask=lambda F:tuple(sorted((r>>3)|(7&(r))*8 for r in F))
    all_seals=0
    path_words=set()
    for j,F in enumerate(S.S):
        x,y,z=S.faces[j]
        v=S.j[mask(F)];a,b,q=S.faces[v]
        assert (x,y,z is not None)==(b,a,q is not None)
        assert can_cover(F)==(z is not None)
        all_seals+=z is not None
        col=T['columns'](F);path_words.update((col[:3],col[3:]))
        # Reflection/transpose, independent from terminal-set vector order.
        if z is not None:
            assert all(not (a&b) for a,b in ((z[0],z[2]),(z[1],z[3])))
    for U in path_words:assert sorted(T['path3'](U))==path_by_masks(U)
    return all_seals

@lru_cache(None)
def alt_pair(points):
    if not points:return ((),)
    if len(points)==2:return ((points,),)
    w=[]
    for j in range(1,len(points)):
        a,b=points[0],points[j]
        for Q in alt_pair(points[1:j]+points[j+1:]):w.append(((a,b),)+Q)
    return tuple(w)
GP=alt_pair(tuple(range(6)))

def independent_ok(C,F):
    """Slow labelled route boxes; independent from the bitset option builder."""
    L=T['columns'](F)
    for Q in GP:
        D=[]
        for a,b in Q:
            m=(1<<a)|(1<<b)
            indexes=tuple(j for j,x in enumerate(L) if (m&x).bit_count()==1)
            D.append(tuple((m,E) for E in alt_pair(indexes)))
        valid=False
        for choice in product(*D):
            W=[list(L)]
            for m,E in choice:
                for u,v in E:
                    for H in W[:]:
                        U=list(H);U[u]^=m;U[v]^=m;W.append(U)
            if all(tuple(sorted(sum(1<<i for i,d in enumerate(U) if d>>k&1)
                                for k in range(6))) in C for U in W):
                valid=True;break
        if not valid:return False
    return True

def independent_close(W):
    while True:
        V={F for F in W if independent_ok(W,F)}
        if V==W:return W
        W=V

def main():
    if len(sys.argv)>1:
        assert T['source_appendix'](Path(sys.argv[1]).read_text())==T['menus']()
    assert len(T['COMMON'])==35 and '1424' in T['menus']()['XI']
    assert [len(V) for V in T['menus']().values()]==[25,28,32,32,33,33,34,36,37,38,39,40]
    S=T['Sieve']()
    sealed=check_fibers(S)
    labels=T['variants']()
    assert len(labels)==71
    E,F,G,live=T['matrix'](S)
    assert E==5041 and len(live)==9 and sum(F.values())==9
    assert F=={('II','II'):1,('VI','VI'):2,('VII','VII'):2,('VIII','VIII'):1,
               ('IX','IX'):1,('XI','XI'):1,('XII','XII'):1}
    assert G=={('IX','IX'):1,('XII','XII'):1}
    U={(c,x):V for c,x,V in labels}
    for c,x,d,y,n,s,j,live_ in live:
        f=U[c,x];g=U[d,y]
        w,_=S.close(S.initial(f,g))
        W={S.S[k] for k in S.visit(w)}
        v,_=S.close(w,True)
        assert independent_close(W)=={S.S[k] for k in S.visit(v)}
        if c in ('IX','XI'):assert T['admissible_edge'](c,f)==((1,2),)
        print(c,x,d,y,'|',n,s[-1],j[-1], '|',tuple(x.bit_count() for x in S.observed(v)),live_)
    print('PASS #966: 701 exterior states, %d independently verified theta completions, 5041 chart pairs, 9 -> 2.'%sealed)

if __name__=='__main__':main()
