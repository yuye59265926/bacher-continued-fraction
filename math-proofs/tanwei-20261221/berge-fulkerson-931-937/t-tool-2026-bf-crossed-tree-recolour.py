"""A484: exact physical-tree-supported recolouring, for #960 pin-2 tree.
It permits any six-colour pair on the chosen support, not only source menus.
"""
from itertools import combinations,product
from pathlib import Path
from runpy import run_path
T=run_path(str(Path(__file__).with_name('t-tool-2026-bf-two-rotation-carrier-geometry.py')))
H=T['H'];A=T['A']

def arch(M):
    R=H['one'](M)
    K=R['carrier'];B=M['B']
    if not R['blocked'] or R['cycle_rank'] or len(K['rot'])!=1:
        raise ValueError('requires blocked minimal one-rotation crossed tree')
    f=K['foot'];p,q=K['pins'];rot=K['rot'][0][2]
    nodes=R['branches'];n,=tuple(v for v in nodes if not any(
        b in (u,w) for u,w,d,e in H['path'](K,p,v) for b in nodes if b!=v))
    s,=tuple(v for v in nodes if v!=n)
    if any(s in (u,v) for u,v,d,e in H['path'](K,f,n)):
        raise ValueError('the reflected pin-3 direction is covered by #960')
    if any(n in (u,v) for u,v,d,e in H['path'](K,q,s)):
        raise ValueError('not the crossed pin-2 layout')
    P=(H['path'](K,n,f),H['path'](K,n,p),H['path'](K,s,q),H['path'](K,n,s))
    J=H['path'](K,s,rot)
    Z=tuple(q[0] for q in M['P']);I={e:i for i,e in enumerate(B['L'])}
    def lic(S):
        x=63
        for (u,v,d,e),(y,z,w,g) in zip(S,S[1:]):
            assert v==y and v in e and v in g
            j,=tuple(i for i,Q in enumerate(B['L']) if v in Q and Q not in (e,g))
            x&=63^Z[j]
        return x
    L=tuple(lic(S) for S in P);r=Z[I[J[0][3]]]
    assert r in (6,10,20,24)
    assert all(g&~a==0 for a,g in zip(L,(18,51,51,33)))
    P=tuple(tuple(I[e] for _,_,_,e in S) for S in P)
    assert sum(map(len,P))==len({i for S in P for i in S})
    return dict(B=B,Z=Z,L=L,r=r,paths=P)

def realize(K,u,w):
    """For specified foot / pin-3 XORs, return actual cap cover or None."""
    d=(u,u^w,w,w)
    if w&K['r'] or any(a&~b for a,b in zip(d,K['L'])):return None
    b=(12,3^u^w,48^w,3,3^u)
    if any(a.bit_count()!=2 for a in b):return None
    q=A['cap'](b)
    if q is None:return None
    V=list(K['Z']);B=K['B']
    for a,S in zip(d,K['paths']):
        for i in S:V[i]^=a
    A['check'](B,V)
    assert tuple(V[i] for i in B['P'])==b
    return dict(boundary=b,six=A['matchings'](B,V,q))

def solve(K):
    """Exact physical criterion; one local witness for each licensed X hue."""
    good=tuple(t for t in (4,8) if t&K['L'][0] and len(K['paths'][1])==1)
    if not good:return None
    out=realize(K,2^good[0],33)
    assert out is not None
    return dict(hue=good[0],**out)

def reference(K):
    """Independent small collar truth table: completeness reference for solve."""
    P=tuple((1<<i)|(1<<j) for i,j in combinations(range(6),2))
    return tuple(Y for x,y in product(P,repeat=2) if (Y:=realize(K,3^x,48^y)) is not None)
