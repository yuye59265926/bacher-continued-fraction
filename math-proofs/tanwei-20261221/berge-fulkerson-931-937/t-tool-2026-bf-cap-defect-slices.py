"""A478: exact cap-defect analysis from a real pure-loop six-cover.
Geometry is a simple cubic graph with a true induced pentagon.  A477 is a
same-directory dependency.  No completeness claim over all seeds or changes.
"""
from collections import Counter
from pathlib import Path
from runpy import run_path

A=run_path(str(Path(__file__).with_name('t-tool-2026-bf-interlacement-palette.py')))
det=A['det']

def edge(u,v):
    return tuple(sorted((u,v)))

def linear_cert(rows,n):
    """Return ('yes', variable bits) or ('no', indices of rows XORing to 0=1)."""
    piv={}
    for i,(a,b) in enumerate(rows):
        k=1<<i
        while a:
            j=a.bit_length()-1
            if j not in piv:
                piv[j]=a,b,k;break
            c,d,r=piv[j];a^=c;b^=d;k^=r
        if not a and b:return 'no',tuple(j for j in range(k.bit_length()) if k>>j&1)
    s=0
    for j,(a,b,k) in sorted(piv.items()):
        if b^((a&s).bit_count()&1):s|=1<<j
    return 'yes',tuple((s>>i)&1 for i in range(n))

def seed(E,H,x,y,F):
    """x,y are indices in H, not vertex names. F row order x,x,y,y,rest,rest.
    Return physical seed, two links, defect parity and inherited directions.
    """
    E=tuple(sorted(E));H=tuple(H)
    if len(H)!=5 or len(set(H))!=5 or not 0<=x<5 or not 0<=y<5 or x==y:
        raise ValueError('pentagon order / singleton indices')
    H0={edge(H[i-1],H[i]) for i in range(5)}
    if H0!={e for e in E if set(e)<=set(H)}:raise ValueError('induced pentagon required')
    L=set(E)-H0;V={u for e in E for u in e}-set(H)
    ports=[{i} for i in (x,x,y,y)]+[set(range(5))-{x,y}]*2
    F=tuple(tuple(R) for R in F)
    if len(F)!=6 or Counter(e for R in F for e in R)!=dict.fromkeys(L,2):
        raise ValueError('six-cover of real pole required')
    for R,p in zip(F,ports):
        Y=V|{H[i] for i in p}
        if 2*len(R)!=len(Y) or {v for e in R for v in e}!=Y:
            raise ValueError('not a matching with prescribed boundary')
    cap=(edge(H[(x+1)%5],H[(x+2)%5]),edge(H[(x+3)%5],H[(x+4)%5]))
    M,N=tuple(sorted(F[0]+cap)),tuple(sorted(F[1]+cap))
    D=A['model'](E,M,N)
    roots={};z={};pal={}
    for k,C in enumerate(D['C']):
        for i,u in enumerate(C):
            a,b=edge(C[i-1],u),edge(u,C[(i+1)%len(C)])
            z[u],=tuple(j for j,R in enumerate(F[2:]) if a in R)
            f,=tuple(j for j,R in enumerate(F[2:]) if b in R)
            pal[u]=z[u]^f;roots[u]=k
    d=tuple(pal[U[0]] for U in D['P'])
    q=tuple(((len(U)-2)&1)^det(v,z[U[0]]^z[U[-1]]) for U,v in zip(D['P'],d))
    assert all(k and k==pal[U[-1]] for U,k in zip(D['P'],d))
    marks=(edge(H[x],H[(x+1)%5]),edge(H[(x+2)%5],H[(x+3)%5]))
    bad=marks if (x-y)%5 in (2,3) else ()
    def weight(U,circuit=False):
        e={edge(a,b) for a,b in zip(U,U[1:])}
        if circuit:e.add(edge(U[0],U[-1]))
        return len(e.intersection(bad))%2
    assert q==tuple(weight(U) for U in D['P'])
    assert all(len(U)%2==weight(U,True) for U in D['N'])
    return dict(D=D, M=M, N=N, x=x, y=y, d=d, delta=q, bad=bad,
                z=z, roots=roots, odd=tuple(U for U in D['N'] if len(U)%2))

def slice_system(B,k):
    """k is the frozen nonzero direction. Other directions may be swapped
    per physical unused path. Initial colour per alternating circle may
    translate by 0 or k. Returns (rows,n) for this exact restricted search.
    """
    if k not in (1,2,3):raise ValueError('nonzero frozen direction')
    D=B['D'];P=D['P'];C=D['C'];d=B['d'];z=B['z']
    act=tuple(i for i,t in enumerate(d) if t!=k)
    b={j:1<<u for u,j in enumerate(act)};r=len(act)
    ends={v:b.get(i,0) for i,U in enumerate(P) for v in (U[0],U[-1])}
    pre={};rows=[]
    for a,U in enumerate(C):
        t=1<<(r+a)
        for u in U:pre[u]=t;t^=ends[u]
        rows.append((t^(1<<(r+a)),0))
    for i,U in enumerate(P):
        u,v=U[0],U[-1]
        t=0 if d[i]==k else pre[u]^pre[v]^(b[i] if det(k,z[u]^z[v]) else 0)
        rows.append((t,B['delta'][i]))
    return rows,r+len(C),act

def realize(B,k,act,w):
    """Realize the affine witness with its exact specified circle phases."""
    D=B['D'];C=D['C'];P=D['P'];d=list(B['d'])
    for i,j in enumerate(act):
        if w[i]:d[j]^=k
    ends={v:d[i] for i,U in enumerate(P) for v in (U[0],U[-1])}
    coats={};colors={}
    for i,U in enumerate(C):
        z=B['z'][U[0]]^(k if w[len(act)+i] else 0);initial=z
        for j,u in enumerate(U):
            colors[u]=z;z^=ends[u]
            coats[edge(u,U[(j+1)%len(U)])]=1<<z
        assert initial==z
    for i,U in enumerate(P):
        z=colors[U[0]];m=15^((1<<z)|(1<<(z^d[i])))
        for a,b in zip(U,U[1:]):coats[edge(a,b)]=m;m^=15
        z=colors[U[-1]];assert m==((1<<z)|(1<<(z^d[i])))
    for U in D['N']:
        assert len(U)%2==0
        for i,u in enumerate(U):coats[edge(u,U[(i+1)%len(U)])]=3 if i%2==0 else 12
    F=tuple(tuple(e for e in D['E'] if coats.get(e,0)>>i&1) for i in range(4))
    return tuple(d),F

def repair(B,k):
    """Either true four residual matching rows or an exact sliced obstruction."""
    if B['odd']:return {'kind':'odd_cycle','witness':B['odd'][0]}
    rows,n,act=slice_system(B,k);flag,W=linear_cert(rows,n)
    if flag=='no':return {'kind':'dual','witness':W}
    d,F=realize(B,k,act,W)
    return {'kind':'cover','d':d,'solution':W,'four':F}

def search(B):
    """Sharper than fixed direction; still only three two-direction slices."""
    if B['odd']:return {'kind':'odd_cycle','witness':B['odd'][0]}
    f=A['complete'](B['D'],B['d'])
    if f is not None:return {'kind':'fixed','d':B['d'],'four':f}
    K=(1,2,3)
    for k in K:
        w=repair(B,k)
        if w['kind']=='cover':return dict(w,frozen=k)
    return {'kind':'outside_slices'}
