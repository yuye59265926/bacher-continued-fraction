"""A463: audit a closed genuine pure-K trajectory of a cubic pentagon pole.
A459 is the sole tool dependency. No claim of deciding the full BF menu,
of bounding the orbit length usefully, or of a monotone release metric.
"""
from pathlib import Path
from runpy import run_path
T=run_path(str(Path(__file__).with_name("t-tool-2026-bf-trajectory-spines.py")))

def orbit(n,E,c,p=0,*,limit=None):
    c0=tuple(c);c=c0;out=[]
    I=T["seed"](n,E,c,p)
    while limit is None or len(out)<limit:
        i=p+len(out);out.append(c);c=T["turn"](n,E,c,i,I=I)["seed"]
        if len(out)%5==0 and c==c0:return tuple(out)
    raise ValueError("orbit did not close within the supplied limit")

def runs(word):
    """(bit, start, length) for maximal cyclic nonconstant runs."""
    n=len(word)
    starts=[i for i,x in enumerate(word) if x!=word[i-1]]
    if not starts:return ()
    return tuple((word[i],i,(j-i)%n) for i,j in zip(starts,starts[1:]+starts[:1]))

def _connected(eids,E):
    if not eids:return False
    vi={}
    for i in sorted(eids):
        for v in E[i]:vi.setdefault(v,[]).append(i)
    start=min(vi); todo=[start]; done={start}
    for v in todo:
        for e in vi[v]:
            a,b=E[e];w=a+b-v
            if w not in done:done.add(w);todo.append(w)
    return len(done)==len(vi)

def audit(n,E,C,p=0):
    """Check one genuine complete trajectory and compute physical time ledgers."""
    L=len(C)
    if L<5 or L%5:raise ValueError("closed phase needs length divisible by five")
    I=T["seed"](n,E,C[0],p);P=[];Q=[];MA=[];NN=[]
    for i,c in enumerate(C):
        a=T["turn"](n,E,c,p+i,I=I)
        if a["seed"]!=tuple(C[(i+1)%L]):raise ValueError("not the pure actual K trajectory")
        P.append(frozenset(a["main"]));Q.append(frozenset(a["companion"]))
        MA.append(T["mask"](c,0));NN.append(T["mask"](c,1))
    G=[sum((MA[i]>>j&1)<<j for j in Q[i]) for i in range(L)]
    Brute=[NN[i]&NN[(i+2)%L]&NN[(i+4)%L] for i in range(L)]
    Sat=[sum((NN[(i+2)%L]>>j&1)<<j for j in Q[i]&Q[(i+2)%L]) for i in range(L)]
    assert all(not a&~b for a,b in zip(Sat,Brute))
    Rel=[set() for _ in range(L)];gain=[set() for _ in range(L)];led=[];balance=0;sum_rel=0
    for e in range(len(E)):
        m=tuple(r>>e&1 for r in MA);g=tuple(r>>e&1 for r in G)
        assert all(not g[i] or m[i] and m[(i+1)%L] for i in range(L))
        assert all((e in P[i])==bool(m[i]^m[(i+1)%L]) for i in range(L))
        b=tuple(i for i in range(L) if g[i-1] and not g[i])
        a=tuple(i for i in range(L) if g[i] and not g[i-1])
        assert len(a)==len(b)
        if max(E[e])<n:
            for i in b:Rel[i].add(e)
            for i in a:gain[i].add(e)
        old=runs(m);zeros={s:k for x,s,k in old if not x}
        assert all(k%2==0 for k in zeros.values())
        decisions=[];proof=[];penalty=0
        if old:
            for s,l in zeros.items():
                k=l//2
                w=[(s+1+2*j)%L for j in range(max(0,k-1))]
                decisions+=w[:-1]
                proof += [u for u,v in zip(w,w[1:]) if e in Q[u] and e in Q[v]]
            bound=sum(t//2 for q,_,t in old if q)
            penalty=sum(t%2 for q,_,t in old if q)+sum(min(t,4) for t in zeros.values())
            assert 2*(len(b)+len(decisions))+penalty<=L
        elif m[0]:
            bound=L//2
        else:
            bound=0
            if L%2:raise ValueError("permanently nonmajor edge in odd return")
            w=[i for i in range(L) if NN[i]>>e&1]
            assert len(w)==L//2
            decisions=w;proof=[i for i in w if e in Q[i] and e in Q[(i+2)%L]]
        assert tuple(sorted(decisions))==tuple(i for i,v in enumerate(Brute) if v>>e&1)
        assert tuple(sorted(proof))==tuple(i for i,v in enumerate(Sat) if v>>e&1)
        assert len(b)<=bound
        gaps=[]
        for i,j in zip(b,b[1:]+b[:1]):
            k=(j-i)%L or L
            l=zeros[(i+1)%L] if e in P[i] else 0
            assert k>=2+l
            gaps.append((i,k,l))
        led.append(dict(major_runs=old,fallen=b,risen=a,gaps=tuple(gaps),
                        pure=tuple(sorted(decisions)),sat=tuple(sorted(proof)),cap=bound))
        if max(E[e])<n:sum_rel+=len(b)
        balance+=penalty
    touched=set().union(*P)
    V={v for j in touched for v in E[j] if v<n}
    frozen=set(range(n))-V; pins={}
    assert _connected(touched,E)
    leaves={I[n+j][0] for j in range(5)}
    for v in range(n):
        if v in frozen:
            j,=tuple(j for j in I[v] if C[0][j]==0)
            assert set(E[j])<=frozen
        else:
            a=tuple(j for j in I[v] if j not in touched)
            assert len(a)<=1
            if a:
                j,=a
                assert C[0][j] in (1,2)
                p0=int(C[0][j]==1);pins[v]=p0
                assert all(i%2==p0 for i,F in enumerate(P) if set(I[v])&F)
    if L%2:
        assert len(touched)==len(E)
    else:
        for i in (0,1):
            X=set().union(*P[i::2]);assert leaves<=X and _connected(X,E)
    for j,(u,v) in enumerate(E):
        if u in pins and v in pins:assert pins[u]==pins[v]
    if frozen: assert all(Brute)
    total_defect=sum(b.bit_count() for b in Brute)
    assert 2*(total_defect+sum(len(y["fallen"]) for y in led))+balance<=L*len(E)
    return dict(period=L,paths=tuple(P),companion=tuple(Q),released=tuple(Rel),captured=tuple(gain),
                ledger=tuple(led),pure=tuple(Brute),saturated=tuple(Sat),touched=frozenset(touched),
                frozen=frozenset(frozen),pins=pins,total_releases=sum_rel,balance_penalty=balance)

def star_certificate(n,E,C,p,i,*,saturate=True):
    """One physical six-row proof on the checked orbit, if this window works."""
    L=len(C)
    return T["outer_complete"](n,E,C[(i+1)%L],C[(i+2)%L],p+i,
        saturate_left=saturate,saturate_right=saturate)["labels"]
