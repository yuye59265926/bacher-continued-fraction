"""A487 revision 2, a physical cut audit for complement-phase locks of a true BF five-pole.
A485 in the same directory (and A480). All five-leg indices in outputs are 1-based.
A surviving audit is not proof of an XI menu.
"""
from itertools import product
from pathlib import Path
from runpy import run_path
P=run_path(str(Path(__file__).with_name('t-tool-2026-bf-projected-short-kempe.py')))
A=P['A']

def cycles(B,Z):
    E=B['L']
    J=tuple(i for i,z in enumerate(Z) if (z&3).bit_count()==1)
    assert not set(B['P'])&set(J)
    _,V,W=P['components'](E,J)
    return {min(F):(F,U) for F,U in zip(W,V)}

def route_table(B,Z):
    return {(i,r):P['paths'](B,Z,(1<<i)|(1<<r))
            for i,r in product(range(2),range(2,6))}

def good(T,i):
    return tuple(z for z in (4,5) if T[i,z][2][0] in (1,4))

def exit_certificate(B,Z,T=None):
    """Search only the indicated disjoint open exchanges at this state."""
    T=route_table(B,Z) if T is None else T
    def give(O,kind):
        F=P['changed'](B,Z,O)
        bd=tuple(F[i] for i in B['P'])
        if kind=='cap':
            ca=A['cap'](bd);assert ca is not None
            return dict(kind=kind,open_moves=O,boundary=bd,six=A['matchings'](B,F,ca))
        assert A['type5'](bd)==((3,5),(3,5)) and A['cap'](bd) is None
        return dict(kind=kind,open_moves=O,boundary=bd,pole=F)
    for i in (0,1):
        for z in good(T,i):
            p=(1<<i)|(1<<z);E=T[i,z][2][1]
            for t in (2,3):
                s,F=T[1-i,t][0]
                if s!=4:
                    assert s in (1,3)
                    return give(((p,E),((1<<(1-i))|(1<<t),F)),'cap')
    for t,u in ((2,3),(3,2)):
        if T[1,t][0][0]==T[0,u][0][0]==4:
            return give(((2|(1<<t),T[1,t][0][1]),(1|(1<<u),T[0,u][0][1])),'forbidden_35')
    return None

def protected_block(B,Z,z=5,at=3):
    """The smallest cycle set whose *complement* may be flipped while
    keeping the entire indicated actual {0,z} path, not merely its ends.
    """
    if z not in (4,5) or at not in (2,3,4,5):raise ValueError('named beta path')
    T=P['paths'](B,Z,1|(1<<z))
    assert T[2][0] in (1,4)
    F=set(T[at-1][1])
    return tuple(sorted(k for k,(J,_) in cycles(B,Z).items() if F.intersection(J)))

def audit(B,Z,F):
    """Check a given real set of {0,1} cycles and the cut lower bound.
    The complement is allowed to keep a beta endpoint by *rerouting*.
    """
    A['check'](B,Z)
    assert tuple(Z[i] for i in B['P'])==P['AB']
    D=cycles(B,Z);F=set(F)
    if not F<=set(D):raise ValueError('unknown original cycle ID')
    def ops(K):return tuple((3,D[k][0]) for k in sorted(K))
    O=ops(F);C=ops(set(D)-F)
    U={v for k in F for v in D[k][1]}
    assert not U.intersection(B['H'])
    cut=tuple(i for i,(u,v) in enumerate(B['L']) if (u in U)!=(v in U))
    assert all(not (Z[i]&3) for i in cut)
    sockets={a:tuple(i for i in cut if Z[i]>>a&1) for a in range(2,6)}
    assert all(len(V)%2==0 for V in sockets.values())
    S=route_table(B,Z)
    V=P['changed'](B,Z,O);K=route_table(B,V)
    W=P['changed'](B,Z,C);T=route_table(B,W)
    assert all(K[i,r]==T[1-i,r] for i,r in product((0,1),range(2,6)))
    g=good(S,0);h=good(T,0)
    altered=tuple(r for r in range(2,6) if any(K[0,r][j][0]!=S[0,r][j][0] for j in S[0,r]))
    assert all(len(sockets[r])>=4 for r in altered)
    out=dict(cycles=tuple(sorted(F)),vertices=tuple(sorted(U)),cut=cut,sockets=sockets,
             altered=altered,old_good=g,complement_good=h)
    if not g or not h:return dict(out,status='premise_absent')
    deficient=tuple(r for r in (2,3)+g if len(sockets[r])<4)
    w=exit_certificate(B,Z,S)
    if w is not None:
        return dict(out,status='exit',deficient=deficient,closed_moves=(),**w)
    w=exit_certificate(B,W,T)
    if w is not None:
        return dict(out,status='exit',deficient=deficient,closed_moves=C,**w)
    assert not deficient and set((2,3)+g)<=set(altered)
    contacts={}
    for r in altered:
        if len(sockets[r])!=4:continue
        p=1|(1<<r);a={};F=set(sockets[r])
        for j in S[0,r]:
            _,E0=P['route'](B,Z,p,j);_,E1=P['route'](B,V,p,j)
            c0=tuple(i for i in E0 if i in F);c1=tuple(i for i in E1 if i in F)
            assert len(c0)==len(c1)==2 and c0[0]==c1[0]
            a[j+1]=c0[0]
        assert set(a.values())==F
        contacts[r]=a
    return dict(out,status='cut_compatible_not_menu',contact_labels=contacts)

def perimeter_words(t=2):
    """The exact LOCAL 8-word test for a one-edge centre, no full realization."""
    if t not in (2,3):raise ValueError('middle companion hue 2 or 3')
    s=5-t
    return tuple((t,s)+w+(s,) for w in product((t,4,5),repeat=5)
                 if all(w.count(i)==k for i,k in ((t,1),(4,2),(5,2)))
                 and all(a!=b for a,b in zip(w,w[1:])))

def perimeter_cut_masks(word):
    L=tuple(word)
    assert all(a!=b and a in (2,3,4,5) for a,b in zip(L,L[-1:]+L[:-1]))
    return tuple(60^((1<<a)|(1<<b)) for a,b in zip(L,L[-1:]+L[:-1]))
