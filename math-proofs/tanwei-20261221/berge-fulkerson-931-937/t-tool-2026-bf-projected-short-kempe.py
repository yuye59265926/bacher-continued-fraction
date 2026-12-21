"""A485: actual tree-exterior routes and projected distinct-contact switches.
A480 is a same-directory dependency for real five-pole verification and caps.
"""
from pathlib import Path
from runpy import run_path
A=run_path(str(Path(__file__).with_name('t-tool-2026-bf-local-palette-core.py')))
AB=(12,3,48,3,3)

def components(E,I):
    nbr={}
    for i in I:
        u,v=E[i];nbr.setdefault(u,[]).append((v,i));nbr.setdefault(v,[]).append((u,i))
    cc={};groups=[];eg=[]
    for u in nbr:
        if u in cc:continue
        k=len(groups);Q=[u];cc[u]=k;F=set()
        for v in Q:
            for w,i in nbr[v]:
                F.add(i)
                if w not in cc:cc[w]=k;Q.append(w)
        groups.append(tuple(Q));eg.append(tuple(sorted(F)))
    return cc,tuple(groups),tuple(eg)

def paths(B,Z,m):
    L=B['L'];H=B['H']
    cc,U,V=components(L,[i for i,z in enumerate(Z) if (z&m).bit_count()==1])
    R={}
    for j,x in enumerate(H):
        if x not in cc:continue
        Q=tuple(i for i,y in enumerate(H) if y in U[cc[x]])
        assert len(Q)==2
        other,=set(Q)-{j};R[j]=(other,V[cc[x]])
    return R

def route(B,Z,m,j):
    y,F=paths(B,Z,m)[j]
    nbr={}
    for k in F:
        u,v=B['L'][k]
        nbr.setdefault(u,[]).append((v,k));nbr.setdefault(v,[]).append((u,k))
    u=B['H'][j];v=B['H'][y];p=-1;S=[]
    while u!=v:
        (w,k),=tuple((w,k) for w,k in nbr[u] if k!=p)
        S.append(k);u,p=w,k
    return y,tuple(S)

def changed(B,Z,ops):
    F=list(Z)
    for m,E in ops:
        for i in E:
            assert (F[i]&m).bit_count()==1
            F[i]^=m
    A['check'](B,F)
    return tuple(F)

def escape(B,Z):
    """Escape XI if both beta routes mate port 3 to 2 or 5."""
    A['check'](B,Z)
    assert tuple(Z[i] for i in B['P'])==AB
    hard={}
    for u,v in ((0,1),(1,0)):
        a=(1<<u)|32
        j,P=route(B,Z,a,2)
        if j==3:return None
        assert j in (1,4)
        for t in (2,3):
            b=(1<<v)|(1<<t);k,Q=route(B,Z,b,0)
            if k!=4:
                F=changed(B,Z,((a,P),(b,Q)));N=tuple(F[i] for i in B['P']);C=A['cap'](N)
                assert C is not None
                return dict(kind='cap',boundary=N,moves=((a,P),(b,Q)),six=A['matchings'](B,F,C))
            hard[v,t]=(b,Q)
    M=(hard[1,2],hard[0,3]);F=changed(B,Z,M);N=tuple(F[i] for i in B['P'])
    assert A['type5'](N)==((3,5),(3,5))
    return dict(kind='forbidden_35',boundary=N,moves=M,left=F)

def projection(B,Z,S):
    """Restrict to three named actual colours and suppress mono-direction
    degree-two chains. Each compressed edge retains all real edge IDs.
    """
    A['check'](B,Z)
    if S.bit_count()!=3:raise ValueError('three selected colours')
    L=B['L'];Q={}
    for i,((u,v),z) in enumerate(zip(L,Z)):
        a=z&S
        if not a:continue
        c=a if a.bit_count()==1 else S^a
        Q.setdefault(u,[]).append((v,i,c));Q.setdefault(v,[]).append((u,i,c))
    used=set();E=[];label=[];lift=[]
    for u,W in sorted(Q.items()):
        if len(W)==2:continue
        assert len(W) in (1,3)
        for v,i,c in W:
            if i in used:continue
            R=[i];used.add(i)
            while len(Q[v])==2:
                (z,j,d),=tuple(t for t in Q[v] if t[1]!=i)
                assert c==d and j not in used
                R.append(j);used.add(j);v,i=z,j
            assert u!=v
            E.append((u,v));label.append(c);lift.append(tuple(R))
    # Unvisited physical components are closed constant-direction chains.
    return dict(E=tuple(E),c=tuple(label),lift=tuple(lift),
                ports=tuple(v for v in B['H'] if v in Q))

def openings(G,h,a):
    assert h!=a
    _,R,_=components(G['E'],[i for i,m in enumerate(G['c']) if m in (h,a)])
    return tuple(sorted(tuple(sorted(set(Q)&set(G['ports']))) for Q in R if set(Q)&set(G['ports'])))

def contact_switch(G,h,a,b,maxlen=None):
    """Constructive sufficient merge certificate. Exact changed-pair
    existence if the permitted cycles all have length 2 or 4.
    """
    E=G['E'];Z=list(G['c']);port=set(G['ports'])
    assert len(port)==4 and len({h,a,b})==3
    assert all(sum(u in e and z==h for e,z in zip(E,Z))==1 for u in port)
    _,_,cycles=components(E,[i for i,z in enumerate(Z) if z in (a,b)])
    assert all(len(R)%2==0 for R in cycles)
    if maxlen is not None:cycles=tuple(R for R in cycles if len(R)<=maxlen)
    old=openings(G,h,a);pending=list(cycles);done=[]
    while True:
        cc,R,_=components(E,[i for i,z in enumerate(Z) if z in (h,a)])
        Q=None
        for W in pending:
            J=[cc[E[i][0]] for i in W if Z[i]==a]
            if len(J)>=2 and len(set(J))==len(J):
                Q=W;break
        if Q is None:
            return dict(changed=False,old=old,new=old,flips=tuple(done),
                        leftovers=tuple(pending),short=all(len(u)<=4 for u in cycles))
        pending.remove(Q);done.append(Q)
        for i in Q:Z[i]^=a^b
        new=openings(dict(G,c=tuple(Z)),h,a)
        if new!=old:
            phys=tuple(tuple(i for j in W for i in G['lift'][j]) for W in done)
            return dict(changed=True,old=old,new=new,flips=tuple(done),physical=phys)

def beta_split(B,Z):
    """Actual divergence vertices when beta0 is 2-3 and beta1 is 2-5,3-4."""
    out=[]
    for j,y in ((1,4),(2,3)):
        k,P=route(B,Z,33,j);r,Q=route(B,Z,34,j)
        if k!=3-j or r!=y:raise ValueError('requires the named distinct beta routes')
        v=B['H'][j];a=-1
        for i,k in zip(P,Q):
            if i!=k:
                assert a>=0
                edges=(a,i,k)
                assert {Z[e]&35 for e in edges}=={1,2,32}
                out.append((v,tuple(B['L'][e] for e in edges)));break
            u,w=B['L'][i];assert v in (u,w)
            v=u+w-v;a=i
        else:raise AssertionError('previous routes have different ends')
    assert out[0][0]!=out[1][0]
    return tuple(out)
