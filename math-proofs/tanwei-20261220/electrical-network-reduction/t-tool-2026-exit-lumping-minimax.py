"""A267: exact finite-state exit-lumping distortion and minimax representative.

Rows Gamma[x,v] are strictly positive exit-state probabilities (or row
weights, normalized automatically). Representative q has positive entries.
Costs use exact Fraction arithmetic; algebraic roots are stored symbolically.
"""
from dataclasses import dataclass
from fractions import Fraction as F


def _solve(A,b):
    W=[list(row)+[q] for row,q in zip(A,b)]
    n=len(W)
    for j in range(n):
        i=next((i for i in range(j,n) if W[i][j]),None)
        if i is None:
            raise ValueError("singular system")
        W[i],W[j]=W[j],W[i]
        t=W[j][j]
        W[j]=[x/t for x in W[j]]
        for i in range(n):
            if i!=j and W[i][j]:
                t=W[i][j]
                W[i]=[x-t*y for x,y in zip(W[i],W[j])]
    return tuple(row[-1] for row in W)


def _rows(rows):
    rows=tuple(tuple(map(F,r)) for r in rows)
    if (not rows or not rows[0] or any(len(r)!=len(rows[0]) or min(r)<=0
            for r in rows)):
        raise ValueError("positive rectangular exit matrix required")
    return tuple(tuple(x/sum(r) for x in r) for r in rows)


def _representative(q,n):
    q=tuple(map(F,q))
    if len(q)!=n or any(x<=0 for x in q):
        raise ValueError("positive representative with matching length required")
    tot=sum(q)
    return tuple(x/tot for x in q)


@dataclass(frozen=True)
class Block:
    leak_indices: tuple
    exit_rows: tuple
    stationary: tuple
    reference: tuple
    mean_leak: F
    commute_bound: F
    coordinate_bounds: tuple


def exit_block(Q,s):
    """Exact Gamma, reflection reference, and mean-leak * commute bounds.

    Q is the full reflecting stochastic matrix. The killed internal matrix is
    Q-diag(s), which requires 0<=s[i]<=Q[i][i]. Q must be irreducible.
    """
    Q=tuple(tuple(map(F,r)) for r in Q)
    s=tuple(map(F,s))
    n=len(Q)
    if (not n or len(s)!=n or any(len(r)!=n or min(r)<0 or sum(r)!=1 for r in Q)):
        raise ValueError("invalid row-stochastic matrix")
    if any(x<0 or x>Q[i][i] for i,x in enumerate(s)) or not any(s):
        raise ValueError("invalid leak probabilities")
    A=[[Q[i][j]-int(i==j) for i in range(n)] for j in range(n)]
    A[-1]=[F(1)]*n
    pi=_solve(A,[F(0)]*(n-1)+[F(1)])
    if min(pi)<=0:
        raise ValueError("reflecting chain must be irreducible")
    leak=tuple(i for i in range(n) if s[i])
    avg=sum(p*q for p,q in zip(pi,s))
    nu=tuple(pi[i]*s[i]/avg for i in leak)
    killed=[[F(i==j)-Q[i][j]+(s[i] if i==j else 0) for j in range(n)] for i in range(n)]
    cols=tuple(_solve(killed,[s[v] if i==v else F(0) for i in range(n)]) for v in leak)
    G=tuple(zip(*cols))
    hit={}
    for v in leak:
        I=[u for u in range(n) if u!=v]
        H=_solve([[F(i==j)-Q[i][j] for j in I] for i in I],[F(1)]*len(I))
        hit[v]=tuple(dict(zip(I,H)).get(i,F(0)) for i in range(n))
    C=max(hit[v][u]+hit[u][v] for v in leak for u in leak)
    hbar={v:sum(p*hit[v][u] for p,u in zip(nu,leak)) for v in leak}
    coordinate=[]
    for u in range(n):
        d=[hbar[v]-hit[v][u] for v in leak]
        coordinate.append(avg*(max(d)-min(d)))
    return Block(leak,G,pi,nu,avg,avg*C,tuple(coordinate))


def distortion(rows,q):
    """Exact sharp arbitrary-exterior multiplicative guarantee."""
    G=_rows(rows)
    q=_representative(q,len(G[0]))
    return max(max(r[v]/q[v] for v in range(len(q)))/
               min(r[v]/q[v] for v in range(len(q))) for r in G)


def _ratios(G):
    n=len(G[0])
    return tuple(tuple(max(r[v]/r[w] for r in G) for w in range(n)) for v in range(n))


@dataclass(frozen=True)
class Center:
    radicand: F
    degree: int
    critical_closed_walk: tuple
    unnormalized: tuple   # q[v] proportional to c * rho ** e

    def accepts(self,tolerance):
        z=F(tolerance)
        return z>0 and z**self.degree>=self.radicand


def optimal_center(rows):
    """Exact minimax factor rho=radicand**(1/degree) and an algebraic q."""
    G=_rows(rows)
    D=_ratios(G)
    n=len(D)
    P=D
    rad,kbest,start=F(1),1,0
    for k in range(1,n+1):
        if k>1:
            P=tuple(tuple(max(P[i][j]*D[j][l] for j in range(n))
                for l in range(n)) for i in range(n))
        for i in range(n):
            if P[i][i]**kbest>rad**k:
                rad,kbest,start=P[i][i],k,i
    # Reconstruct a critical walk using only a one-source replay.
    old=[None]*n
    old[start]=F(1)
    prev=[]
    for _ in range(kbest):
        vv=[max((a*D[i][j],i) for i,a in enumerate(old) if a is not None)
            for j in range(n)]
        old=[a for a,i in vv]
        prev.append([i for a,i in vv])
    path=[start]
    for p in reversed(prev):
        path.append(p[path[-1]])
    path=tuple(reversed(path))
    assert path[0]==start and old[start]==rad

    def lt(a,b):
        return a[0]**kbest*rad**a[1] < b[0]**kbest*rad**b[1]
    q=[(F(1),0)]*n
    for _ in range(n-1):
        nxt=q.copy()
        for v,(a,e) in enumerate(q):
            for w in range(n):
                m=(a/D[v][w],e+1)
                if lt(m,nxt[w]):
                    nxt[w]=m
        q=nxt
    for v,(a,e) in enumerate(q):
        for w in range(n):
            assert not lt((a/D[v][w],e+1),q[w])
    return Center(rad,kbest,path,tuple(q))


def rational_representative(rows,factor):
    """Exact positive rational q if the given rational factor is feasible."""
    G=_rows(rows)
    u=F(factor)
    if u<1:
        return None
    D=_ratios(G)
    n=len(D)
    q=[F(1)]*n
    for _ in range(n-1):
        q=[min(q[j],*(q[i]*u/D[i][j] for i in range(n))) for j in range(n)]
    if any(q[j]>q[i]*u/D[i][j] for i in range(n) for j in range(n)):
        return None
    return _representative(q,n)


def exterior_trial(rows,q,entry,good,bad,small):
    """Return true/reference target hit for an exterior with return-to-entry.

    The good exit state uses probability 'small' for success, the bad exit
    fails, and every otherwise unassigned exit returns to the selected entry.
    """
    G=_rows(rows)
    q=_representative(q,len(G[0]))
    e=F(small)
    if not 0<e<=1 or good==bad:
        raise ValueError("invalid trial")
    g=G[entry]
    p=e*g[good]/(e*g[good]+g[bad])
    r=e*q[good]/(e*q[good]+q[bad])
    return p,r
