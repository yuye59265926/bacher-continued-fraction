"""Sparse marginal extension and exact anchored reconstruction.

Tables: sorted tuple of integer coordinate labels -> {value tuple: mass}.
Masses use fractions.Fraction. Tools do not infer promise validity from the
small reconstruction query count; audit() checks all supplied projections.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product


def scopes(n,k):
    for size in range(min(n,k)+1):
        yield from combinations(range(n),size)


def project(S,row,T):
    idx=tuple(S.index(i) for i in T)
    out=Counter()
    for w,p in row.items():
        out[tuple(w[i] for i in idx)]+=p
    return dict((x,p) for x,p in out.items() if p)


def compile_tables(n,words,k):
    return {S:project(tuple(range(n)),words,S) for S in scopes(n,k)}


def audit(n,k,tables,cap=None,denom=None):
    if set(tables)!=set(scopes(n,k)):
        raise ValueError("incomplete or extraneous scope set")
    jobs=0
    for S,row in tables.items():
        if any(len(x)!=len(S) or w<=0 for x,w in row.items()) or sum(row.values())!=1:
            raise ValueError(f"invalid local law {S}")
        if cap is not None and len(row)>cap:
            raise ValueError(f"support too large {S}")
        if denom is not None and any((Q(w)*denom).denominator!=1 for w in row.values()):
            raise ValueError(f"off the probability grid {S}")
        for i in S:
            I=tuple(j for j in S if j!=i)
            if project(S,row,I)!=tables[I]:
                raise ValueError(f"inconsistent marginal {S} -> {I}")
            jobs+=1
    return jobs


def anchor_width(q,counts):
    if any(c<=0 or int(c)!=c for c in counts) or sum(counts)!=q or len(counts)<2:
        raise ValueError("need positive nonconstant marker counts totaling q")
    return 2+max(max(counts),q.bit_length()-1)


def greedy_oracle(n,read,preferred=None):
    """Recover by conditional singleton queries; return law and actual scopes.

    The caller supplies a compatible oracle with a theorem's depth promise.
    This function alone is not a test of the promise.
    """
    queried={}
    def get(S):
        if S not in queried:
            queried[S]=read(S)
        return queried[S]
    out=Counter()
    def step(prefix,mass,first=False):
        A=tuple(sorted(prefix))
        if len(A)==n:
            out[tuple(prefix[i] for i in range(n))]+=mass
            return
        choices=[]
        for i in range(n):
            if i in prefix:
                continue
            S=tuple(sorted(A+(i,)))
            idx=tuple((S.index(j),v) for j,v in prefix.items())
            l=S.index(i)
            v=Counter()
            for x,w in get(S).items():
                if all(x[j]==z for j,z in idx):
                    v[x[l]]+=w
            if sum(v.values())!=mass:
                raise ValueError("query contradicts conditioning mass")
            choices.append((i,v))
        varying=[(i,v) for i,v in choices if len(v)>1]
        if not varying:
            U=prefix|{i:next(iter(v)) for i,v in choices}
            out[tuple(U[i] for i in range(n))]+=mass
            return
        if first and preferred is not None:
            i,v=next(((i,v) for i,v in varying if i==preferred),(-1,{}))
            if i<0:
                raise ValueError("preferred marker must be nonconstant")
        else:
            i,v=min(varying,key=lambda z:(max(z[1].values()),z[0]))
        for w,p in v.items():
            step(prefix|{i:w},p)
    step({},Q(1),True)
    return dict(out),tuple(queried)


def extend(n,k,tables,q,denom=False,marker=None,verify=True):
    """The two sharp extension promises, with optional exhaustive checking."""
    if not 1<=q or not 0<=k<=n:
        raise ValueError("invalid support cap or level")
    need=1 if q==1 else q+1
    if marker is not None:
        if not denom:
            raise ValueError("a reduced marker threshold assumes fixed denominator")
        K=tables[(marker,)]
        if any((q*Q(x)).denominator!=1 for x in K.values()):
            raise ValueError("marker off grid")
        need=anchor_width(q,tuple(int(q*x) for x in K.values()))
    if k<min(n,need):
        raise ValueError("marginals below the certified level")
    if verify:
        audit(n,k,tables,cap=q,denom=q if denom else None)
    if k==n:
        return tables[tuple(range(n))],(tuple(range(n)),)
    W,S=greedy_oracle(n,tables.__getitem__,preferred=marker)
    if len(W)>q or (verify and compile_tables(n,W,k)!=tables):
        raise ValueError("reconstructed law contradicts supplied data")
    return W,S


def exclusive(q):
    """q+1 bits with q-wise consistency, not globally extendable for q>=2."""
    if q<2:
        raise ValueError("counterexample requires q>=2")
    n=q+1
    tabs={}
    for S in scopes(n,q):
        j=len(S)
        row={tuple(int(x==i) for x in range(j)):Q(1,q) for i in range(j)}
        if j<q:
            row[(0,)*j]=Q(q-j,q)
        tabs[S]=row
    return n,q,tabs


def marker_counter(q,counts):
    """Sharp witness one level below the reduced marker threshold."""
    need=anchor_width(q,counts)
    r=max(counts)
    l=q.bit_length()-1
    k=need-1
    n=k+1 # marker coordinate 0, remaining coordinates binary
    if r>=l:
        a=tuple(counts).index(r)
        tables={}
        for S in scopes(n,k):
            J=tuple(i for i in S if i)
            j=len(J)
            if 0 in S:
                x={(i,)+(0,)*j:Q(c-j*(i==a),q)
                   for i,c in enumerate(counts) if c-j*(i==a)}
                for i in range(j):
                    x[(a,)+tuple(int(d==i) for d in range(j))]=Q(1,q)
            else:
                x={tuple(int(d==i) for d in range(j)):Q(1,q) for i in range(j)}
                if j<q:
                    x[(0,)*j]=Q(q-j,q)
            tables[S]=x
        return n,k,tables,"conditioned exclusive"
    U=[x for x in product((0,1),repeat=k) if sum(x)%2==0]
    tail=q-len(U)
    U.extend([(0,)*k]*tail)
    tags=[i for i,c in enumerate(counts) for _ in range(c)]
    W=Counter((a,)+b for a,b in zip(tags,U))
    tables=compile_tables(n,{z:Q(v,q) for z,v in W.items()},k)
    row={x:Q(1,q) for x in product((0,1),repeat=k) if sum(x)%2==1}
    if tail:
        row[(0,)*k]=Q(tail,q)
    tables[tuple(range(1,n))]=row
    return n,k,tables,"conditioned parity"


def tv(A,B):
    return sum(abs(Q(A.get(x,0))-Q(B.get(x,0))) for x in A.keys()|B.keys())/2


def exclusive_tv_cap(q,singletons_fixed=False):
    """Exact minimax local TV errors for the exclusive example."""
    if q<2:
        raise ValueError("requires q>=2")
    return Q(1,q if singletons_fixed and q>=3 else q+1)


def nearest_grid(row,q):
    """Largest-remainder grid projection; output grid law and actual TV."""
    if not 1<=q or any(x<=0 for x in row.values()) or sum(row.values())!=1:
        raise ValueError("need positive law and q>=1")
    floors={a:int(q*x) for a,x in row.items()}
    left=q-sum(floors.values())
    for a in sorted(row,key=lambda a:q*row[a]-floors[a],reverse=True)[:left]:
        floors[a]+=1
    ans={a:Q(f,q) for a,f in floors.items() if f}
    return ans,tv(row,ans)


if __name__=="__main__":
    for counts in ((3,3),(2,2,2,2),(1,)*8):
        q=sum(counts)
        n,k,T,why=marker_counter(q,counts)
        print(counts,"counter at level",k,why,"projection checks",audit(n,k,T,denom=q))
