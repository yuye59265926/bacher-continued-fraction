from pathlib import Path
from runpy import run_path

def use(f):return run_path(str(Path(__file__).with_name(f)))
A=use('t-tool-2026-bf-physical-bank-obstruction.py')
B=use('t-tool-2026-bf-single-bridge-product.py')
R=B['R']
T=((0,2,0),(0,7,2),(0,10,1),(1,6,2),(1,8,0),(1,21,1),(2,8,1),(2,12,2),
   (3,4,1),(3,5,2),(3,9,0),(4,12,0),(4,13,2),(5,7,0),(5,20,1),(6,9,1),
   (6,11,0),(7,14,1),(8,15,2),(9,18,2),(10,11,2),(10,13,0),(11,16,1),(12,17,1),(13,19,1))
E=tuple((i,j) for i,j,k in T)
W=tuple((12,3,48)[k] for i,j,k in T)
U=tuple(range(14,18));V=tuple(range(18,22))
ports=tuple(next(i for i,(a,b) in enumerate(E) if b==v) for v in U+V)
pinned={v:W[k] for v,k in zip(U+V,ports)}
X=((5,7),(13,))  # actual bottleneck edge and ID
J=(22,16,15,10,8,11,23)  # actual same-bank open component

def full_graph(Y):
    F=[]
    for a,b in E:
        F.append((a+10,b+10 if b<14 else b-13 if b<18 else b-12))
    F.append((0,5))
    B=tuple(Y[j] for j in ports)
    x=63
    for z in B[:4]:x^=z
    H=B[4:]
    L=R['rim']((x,)+B[:4]);N=R['rim']((x,)+H)
    for v in (0,5):F.extend((v+j,v+(j+1)%5) for j in range(5))
    masks=tuple(Y)+(x,)+(L or ())+(N or ())
    return tuple(F),masks,(L,N)

def small_shores(G,n):
    # Independent explicit all 2^(n-1) binary shores; Gray incremental cut.
    D=[0]*n
    for u,v in G:D[u]|=1<<v;D[v]|=1<<u
    z=0;q=0;Q=set()
    for i in range(1,1<<(n-1)):
        v=(i&-i).bit_length()-1
        add=not (z>>v&1);d=3-2*(z&D[v]).bit_count()
        q+=d if add else -d
        z^=1<<v
        if q<=5 and 5<=z.bit_count()<=n-5:Q.add((q,z))
    return Q

def tiny_cycles(G,n):
    D=[set() for _ in range(n)]
    for u,v in G:D[u].add(v);D[v].add(u)
    Q=set()
    for x in range(n):
        def dfs(P):
            if len(P)>=3 and x in D[P[-1]]:Q.add(tuple(sorted(P)))
            if len(P)<5:
                for u in D[P[-1]]:
                    if u>x and u not in P:dfs(P+(u,))
        dfs((x,))
    return Q

def run():
    G,_,(M,N)=full_graph(W)
    assert len(G)==36 and len({tuple(sorted(e)) for e in G})==36
    assert all(sum(v in e for e in G)==3 for v in range(24))
    assert tiny_cycles(G,24)=={tuple(range(5)),tuple(range(5,10))}
    assert small_shores(G,24)=={(5,31),(5,992)}
    assert M is None and N is not None
    assert B['A']['captype']((12,)+tuple(pinned[u] for u in U))=='1313'
    assert '1313' in B['A']['menus']()['XI']
    R0=A['trace'](E,W,(U,V))
    assert A['crosscount'](R0)==8 and not any(x['cycles'] for x in R0.values())
    paths=[set(Q) for R1 in R0.values() for _,Q in R1['cross']]
    assert set.intersection(*paths)==set(X[1])
    D,O=A['fixed_completions'](E,pinned)
    assert tuple(map(len,D))==(1,1,3,3,1,1) and O==(W,)
    L=tuple(e for e in E if e!=X[0])
    routes=B['bank_connection'](L,U,V)
    assert routes['number']==4
    for v in set(range(14))-{i for i,j in E if j>=14}:
        assert B['bank_connection'](E,U,V,(v,))['number']==4
    assert all(sum(set(P)&set(Q)!=set() for Q in routes['paths'])==1 for P in routes['paths'])
    for path in routes['paths']:
        edges=tuple(E.index((a,b) if (a,b) in E else (b,a)) for a,b in zip(path,path[1:]))
        assert all(not all((W[e]&((1<<a)|(1<<b))).bit_count()==1 for e in edges)
                   for a,b in A['PALETTES'])
    C,rows,S=A['shared_support'](E,W,(U,V),(0,2),(1,3),J)
    assert C==(8,12,12,16)
    assert tuple(bool(full_graph(Y)[2][0]) for Y in S)==(False,False,False,True)
    assert all(full_graph(Y)[2][1] is not None for Y in S)
    H,Y,_=full_graph(S[-1])
    A['validate'](H,Y,())
    print('PASS #969: actual uniquely pinned C=8; all 8 routes share edge',X[0],
          '; no closed active component.')
    print('PASS #969: only the two pentagon cyclic <=5 cuts; four disjoint paths avoid that edge:',
          routes['paths'])
    print('PASS #969: crossed-support table C =',C,'; final actual BF cover of the 24-point graph.')
if __name__=='__main__':run()
