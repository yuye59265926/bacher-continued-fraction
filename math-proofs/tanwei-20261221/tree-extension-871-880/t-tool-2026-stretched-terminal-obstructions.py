"""Arbitrarily stretched trivalent obstruction and two-family core covers.

Reads A389 (and thus A387) next to this file. Uses a proper 3-edge-colored
3-regular base. The symmetric expansion h>=1/12 is a theorem precondition,
not inferred from samples. The output of place is a genuinely planar layout.
"""
from fractions import Fraction as Q
from pathlib import Path
import runpy

A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-planar-folded-wire.py")))
D=A["D"];Z=A["ZERO"];HEX=A["HEX"];word=A["WORD"]
plus,sub,scale,dot,place=(A[j] for j in ("plus","minus","scale","dot","place"))


def padded_wire(c,loops):
    """q=8+6*loops steps: repeat a closed hex loop, then the eight-step word."""
    if c not in (0,1,2) or type(loops) is not int or loops<0:
        raise ValueError("invalid color or loop count")
    seq=tuple(range(6))*loops+word
    f=[HEX[(i+2*c)%6] for i in seq]
    acc=[Z]
    for x in f:acc.append(plus(acc[-1],x))
    assert acc[-1]==Z and f[0]==scale(-1,f[-1])
    assert all(dot(f[i],f[i+1],D)==Q(1,2) for i in range(len(f)-1))
    return acc


def build(vertices,colored_edges,loops):
    V=list(vertices);E=list(colored_edges); A0={u:[] for u in V}; es=set()
    if len(A0)!=len(V) or not V:raise ValueError("bad base")
    for u,v,c in E:
        e=frozenset((u,v))
        if u not in A0 or v not in A0 or u==v or e in es:raise ValueError("bad edge")
        es.add(e);A0[u].append(c);A0[v].append(c)
    if any(sorted(a)!=[0,1,2] for a in A0.values()):
        raise ValueError("need a proper cubic edge coloring")
    q=8+6*loops;K=100*q;t=Q(1,64*(K+1)**2);s=1/(1-t)
    B={(0,v) for v in V};X={v:Z for v in B}
    stub={};edges=[];wires=[]
    for j,(v,w,c) in enumerate(E):
        W=[(0,v)]+[(1,j,i) for i in range(1,q)]+[(0,w)]
        P=padded_wire(c,loops)
        wires.append(W);edges.extend(zip(W,W[1:]))
        for i in range(1,q):
            p=W[i];X[p]=P[i]
            stub[p]=plus(sub(P[i-1],P[i]),sub(P[i+1],P[i]))
            assert dot(stub[p],stub[p],D)==1
    assert len(X)==len(V)+(q-1)*len(E)
    sig={v:Z for v in X}
    for v,w in edges:
        f=sub(X[w],X[v]);assert dot(f,f,D)==1
        sig[v]=plus(sig[v],f);sig[w]=sub(sig[w],f)
    assert all(sig[v]==Z for v in B)
    assert all(sig[v]==stub[v] for v in stub)
    T={v:plus(scale(s,sub(X[v],f)),(t*Q(i+1,100*(len(stub)+1)),Q(0)))
       for i,(v,f) in enumerate(stub.items())}
    assert len(set(T.values()))==len(T) and all(dot(p,p,D)<Q(121,4) for p in T.values())
    return dict(base=V,baseedges=E,branch=B,free=X,stubs=stub,targets=T,spine=edges,wires=wires,
                q=q,K=K,t=t,s=s,M=len(stub)//2)


def cover_core(data,R,add_leaves=True):
    """Two R-disjoint families of diameter <=3(ceil(R)+1)+2.
    Applies once the core subdivision length q >= 6(ceil(R)+1).
    No metric searches or blowups in target space are needed.
    """
    R=Q(R)
    if R<0:raise ValueError("negative scale")
    L=-(-R//1)+1;q=data["q"]
    if q<6*L:raise ValueError("not yet stretched past this scale")
    star={v:{v} for v in data["branch"]}; rest=[[],[]]
    for W in data["wires"]:
        star[W[0]].update(W[1:L+1]);star[W[-1]].update(W[-L-1:-1])
        gap=W[L+1:-L-1];m=len(gap)
        p=m//L
        if p%2==0:p-=1
        assert p>=1
        z,b=divmod(m,p);i=0
        for j in range(p):
            length=z+(j<b)
            assert L<=length<=3*L
            rest[1-j%2].append(set(gap[i:i+length]));i+=length
        assert i==m
    ans=[list(star.values())+rest[0],rest[1]]
    seen=set()
    for F in ans:
        for U in F:
            assert not U&seen
            seen|=U
            if add_leaves:
                U.update((2,v) for v in list(U) if v in data["stubs"])
    assert seen==data["free"].keys()
    return ans,3*L+(2 if add_leaves else 0)
