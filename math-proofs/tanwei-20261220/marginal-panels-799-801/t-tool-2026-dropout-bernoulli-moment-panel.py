"""A322: sparse low-order moment panels for two product Bernoullis.
Only distinct-index centered pair/triple scalars count; means given.
Standard-library exact design checks and a Decimal reference decoder.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import combinations


def graph_relation(vertices,edges):
    """Returns (connected, bipartite). Empty graph: not connected."""
    V=set(vertices)
    nbr={i:[] for i in V}
    for u,v in edges:
        if u in V and v in V:
            nbr[u].append(v); nbr[v].append(u)
    colors={}
    parts=0
    binary=True
    for start in sorted(V):
        if start in colors:
            continue
        parts+=1
        colors[start]=0
        Q=[start]
        for u in Q:
            for v in nbr[u]:
                if v not in colors:
                    colors[v]=1-colors[u]
                    Q.append(v)
                elif colors[v]==colors[u]:
                    binary=False
    return parts==1,binary


def panel_failures(n,edges,triples,max_zeros=1):
    """Exact graph/hypergraph test, enumerative in max_zeros.
    Returns (deletion tuple, graph state, whether an active triple exists).
    """
    if max_zeros<0 or max_zeros>n-3:
        raise ValueError("need at least three genuinely varying coordinates")
    E=tuple(tuple(sorted(e)) for e in edges)
    T=tuple(tuple(sorted(t)) for t in triples)
    V=set(range(n))
    if any(len(e)!=2 or len(set(e))!=2 or not set(e)<=V for e in E) or any(
            len(t)!=3 or len(set(t))!=3 or not set(t)<=V for t in T):
        raise ValueError("simple graph/hypergraph required")
    out=[]
    for r in range(max_zeros+1):
        for Z in combinations(range(n),r):
            I=V-set(Z)
            g=graph_relation(I,E)
            tau=any(set(t)<=I for t in T)
            if g!=(True,False) or not tau:
                out.append((Z,g,tau))
    return out


def minimum_one_dropout(n):
    """Return simultaneous optimal fixed pair and triple sets for n>=4."""
    if n<4:
        raise ValueError("need n>=4")
    if n==4:
        return tuple(combinations(range(4),2)),tuple(combinations(range(4),3))
    if n==5:
        E=tuple(combinations(range(4),2))+((0,4),(1,4))
        return E,((0,1,2),(0,3,4),(1,3,4))
    T=((0,1,2),(3,4,5))
    P=(0,)+tuple(range(6,n))+(3,)
    E=tuple(combinations(T[0],2))+tuple(combinations(T[1],2))
    E+=((1,4),)+tuple(tuple(sorted(q)) for q in zip(P,P[1:]))
    return E,T


def _rank(A,p=None):
    if not A:
        return 0
    B=[list(map(F,u)) if p is None else [int(a)%2 for a in u] for u in A]
    d=0
    for j in range(len(B[0])):
        k=next((i for i in range(d,len(B)) if B[i][j]),None)
        if k is None:
            continue
        B[d],B[k]=B[k],B[d]
        if p is None:
            a=B[d][j]
            B[d]=[s/a for s in B[d]]
        for i in range(d+1,len(B)):
            a=B[i][j]
            if not a:
                continue
            B[i]=[x-a*y for x,y in zip(B[i],B[d])] if p is None else [x^y for x,y in zip(B[i],B[d])]
        d+=1
        if d==len(B):
            break
    return d


def unbalanced_ranks(n,edges,triples):
    """Exactly the two ranks when all contrasts and imbalance are nonzero."""
    M=[tuple(int(i in a) for i in range(n))+(k,) for k,S in ((0,edges),(1,triples)) for a in S]
    return _rank(M),_rank(M,2)


def unbalanced_minimal(n):
    """One pair and n triples, all contrasts and imbalance required nonzero."""
    if n<4:
        raise ValueError("n>=4 for the one-pair construction")
    S={0,1,2}
    T=[tuple(sorted(S))]
    J=[(0,j) for j in range(3,n)]+[(1,3),(2,3)]
    for i,j in J:
        T.append(tuple(sorted((S-{i})|{j})))
    return ((0,1),),tuple(T)


def moments(weight,plus,minus,edges,triples):
    """Model moment formulas, exact if inputs are Fraction."""
    w=weight
    mu=tuple(w*p+(1-w)*q for p,q in zip(plus,minus))
    d=tuple(p-q for p,q in zip(plus,minus))
    v=w*(1-w)
    return (mu,{tuple(e):v*d[e[0]]*d[e[1]] for e in edges},
            {tuple(t):v*(1-2*w)*d[t[0]]*d[t[1]]*d[t[2]] for t in triples})


def decimal(x):
    return D(x.numerator)/D(x.denominator) if isinstance(x,F) else D(x)


def recover(means,pairs,triples,eta=None,precision=70):
    """Decoder for active induced graph connected and nonbipartite.
    With a supplied lower bound eta (|s_i|>=eta when
    nonzero), discard |pair|<eta^2/2. eta=None means exact-zero support rule.
    Input bounded noise is accepted, not statistically estimated. Returns
    (weight, plus, minus, active). First active contrast oriented positive.
    """
    with localcontext() as ctx:
        ctx.prec=precision
        m=tuple(map(decimal,means))
        n=len(m)
        floor=None if eta is None else decimal(eta)**2/2
        C={tuple(sorted(a)):decimal(b) for a,b in pairs.items()}
        R={tuple(sorted(a)):decimal(b) for a,b in triples.items()}
        E={e:c for e,c in C.items() if c and (floor is None or abs(c)>=floor)}
        I=sorted({i for q in E for i in q})
        if graph_relation(I,E)!=(True,False):
            raise ValueError("active graph does not identify the pair factors")
        nbr={i:[] for i in I}
        for (i,j),c in E.items():
            nbr[i].append((j,c)); nbr[j].append((i,c))
        r=I[0]
        sign={r:1}
        a={r:1}
        b={r:D(0)}
        order=[r]
        for i in order:
            for j,c in nbr[i]:
                s=1 if c>0 else -1
                if j not in sign:
                    sign[j]=sign[i]*s
                    a[j]=-a[i]
                    b[j]=abs(c).ln()-b[i]
                    order.append(j)
                elif sign[j]!=sign[i]*s:
                    raise ValueError("inconsistent observed signs")
        i,j=min(e for e in E if a[e[0]]+a[e[1]])
        root=(abs(E[i,j]).ln()-b[i]-b[j])/(a[i]+a[j])
        s=[D(0)]*n
        for i in I:
            s[i]=sign[i]*(a[i]*root+b[i]).exp()
        candidates=[(abs(s[i]*s[j]*s[k]),(i,j,k)) for i,j,k in R if s[i] and s[j] and s[k]]
        if not candidates:
            raise ValueError("no reported triple on the active support")
        _,(i,j,k)=max(candidates)
        t=R[i,j,k]/(s[i]*s[j]*s[k])
        u=(t*t+4).sqrt()
        w=(1-t/u)/2
        up=(t+u)/2; dn=(t-u)/2
        clip=lambda a:min(D(1),max(D(0),a))
        return w,tuple(clip(a+up*x) for a,x in zip(m,s)),tuple(clip(a+dn*x) for a,x in zip(m,s)),tuple(I)
