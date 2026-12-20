"""Exact small additive three-scan certificate for half-grid witnesses.

The three noiseless directions are x, y, x+y. Pairings encode the case in
which each recorded scalar level appears twice in a list of 2k profiles.
Uses exact Fraction nullspaces, a forced-cell test and a finite cut-off
enumerator. Not an algorithm for general numerical matching problems.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import lcm


def triples(x,y,z):
    if any(len(set(c))!=len(c) for c in (x,y,z)) or not len(x)==len(y)==len(z):
        raise ValueError("the three lists must have equal lengths, no repeats")
    J={F(v):i for i,v in enumerate(z)}
    return tuple((i,j,J[F(a)+F(b)]) for i,a in enumerate(x) for j,b in enumerate(y)
                 if F(a)+F(b) in J)


def small_matching(E,k):
    """Explicit permutation check with a small-instance cap."""
    if not 0<=k<=8:
        raise ValueError("this certificate only handles k<=8")
    E=set(E)
    J={(i,j):l for i,j,l in E}
    if len(J)!=len(E):
        raise ValueError("an additive x,y pair has at most one sum label")
    for p in permutations(range(k)):
        if all((i,j) in J for i,j in enumerate(p)):
            Z=tuple(J[i,j] for i,j in enumerate(p))
            if len(set(Z))==k:
                return tuple(zip(range(k),p,Z))
    return None


def bipartite(pairings,n):
    G=[[] for _ in range(n)]
    for P in pairings:
        for i,j in P:
            G[i].append(j)
            G[j].append(i)
    C={}
    components=[]
    for r in range(n):
        if r in C:
            continue
        C[r]=0
        todo=[r]
        rows=[]
        odd=False
        while todo:
            i=todo.pop()
            rows.append(i)
            for j in G[i]:
                if j not in C:
                    C[j]=1-C[i]
                    todo.append(j)
                elif C[j]==C[i]:
                    odd=True
        components.append((tuple(sorted(rows)),odd))
    return C,tuple(components)


def pairings_to_profiles(P):
    P=tuple(tuple(tuple(edge) for edge in axis) for axis in P)
    if len(P)!=3 or not len(P[0]) or any(len(axis)!=len(P[0]) for axis in P):
        raise ValueError("need three perfect matchings")
    k=len(P[0])
    J=[]
    for axis in P:
        if any(len(edge)!=2 for edge in axis):
            raise ValueError("need pairs")
        D={i:r for r,t in enumerate(axis) for i in t}
        if len(D)!=2*k or set(D)!=set(range(2*k)):
            raise ValueError("labels must each occur once per axis")
        J.append(D)
    E=tuple(tuple(D[i] for D in J) for i in range(2*k))
    if any(len(set((p[j],p[(j+1)%3]) for p in E))!=2*k for j in range(3)):
        raise ValueError("two distinct profiles may not share two scalar levels")
    return E


def null_forms(E,k):
    """Tuple of linear forms for the 3k coordinates on the additive kernel."""
    n=3*k
    A=[]
    for a,b,c in E:
        T=[F(0)]*n
        T[a]=T[k+b]=F(1)
        T[2*k+c]=F(-1)
        A.append(T)
    p=[]
    j=0
    for i in range(n):
        h=next((r for r in range(j,len(A)) if A[r][i]),None)
        if h is None:
            continue
        A[j],A[h]=A[h],A[j]
        u=A[j][i]
        A[j]=[t/u for t in A[j]]
        for h in range(len(A)):
            if h!=j and A[h][i]:
                u=A[h][i]
                A[h]=[v-u*w for v,w in zip(A[h],A[j])]
        p.append(i)
        j+=1
    free=tuple(i for i in range(n) if i not in p)
    B=[None]*n
    for j,i in enumerate(free):
        B[i]=tuple(F(j==s) for s in range(len(free)))
    for j,i in enumerate(p):
        B[i]=tuple(-A[j][h] for h in free)
    return tuple(B)


@dataclass(frozen=True)
class Arithmetic:
    realizable: bool
    forced: tuple
    forms: tuple


def arithmetic(pairings):
    P=tuple(tuple(tuple(e) for e in a) for a in pairings)
    E=pairings_to_profiles(P)
    k=len(E)//2
    B=null_forms(E,k)
    if any(len(set(B[j*k:(j+1)*k]))<k for j in range(3)):
        return Arithmetic(False,(),B)
    Z={v:i for i,v in enumerate(B[2*k:])}
    F0=[]
    for i,j in product(range(k),repeat=2):
        Q=tuple(x+y for x,y in zip(B[i],B[k+j]))
        if Q in Z:
            F0.append((i,j,Z[Q]))
    return Arithmetic(True,tuple(F0),B)


def realize(pairings):
    """Integer realization achieving *exactly* the forced cell table."""
    a=arithmetic(pairings)
    if not a.realizable:
        raise ValueError("some scalar levels are forced equal")
    D=lcm(*(x.denominator for s in a.forms for x in s))
    B=tuple(tuple(int(D*x) for x in s) for s in a.forms)
    base=1+3*max(sum(abs(x) for x in s) for s in B)
    q=tuple(sum(x*base**j for j,x in enumerate(s)) for s in B)
    k=len(q)//3
    out=(q[:k],q[k:2*k],q[2*k:])
    assert triples(*out)==a.forced
    return out


def partitions(total,start=2):
    if not total:
        yield ()
    for i in range(start,total+1):
        for t in partitions(total-i,i):
            yield (i,)+t


def canonical_pair(part):
    X=[]
    Y=[]
    start=0
    for l in part:
        for j in range(l):
            X.append((2*(start+j),2*(start+j)+1))
            Y.append(tuple(sorted((2*(start+j)+1,2*(start+(j+1)%l)))))
        start+=l
    return tuple(X),tuple(Y)


def admissible_third(vertices,forbidden):
    if not vertices:
        yield ()
        return
    i=vertices[0]
    for j in vertices[1:]:
        if (i,j) not in forbidden:
            for t in admissible_third(tuple(v for v in vertices if v not in (i,j)), forbidden):
                yield ((i,j),)+t


def classify_small(k):
    """Rows (cycle profile, total, bipartite, collapse, rescued, obstruction)."""
    if not 2<=k<=6:
        raise ValueError("exhaustive catalogue cutoff is 2<=k<=6")
    out=[]
    for part in partitions(k):
        X,Y=canonical_pair(part)
        C=[0]*5
        for Z in admissible_third(tuple(range(2*k)),set(X+Y)):
            C[0]+=1
            P=(X,Y,Z)
            _,cc=bipartite(P,2*k)
            if not any(o for _,o in cc):
                C[1]+=1
                continue
            a=arithmetic(P)
            if not a.realizable:
                C[2]+=1
            elif small_matching(a.forced,k):
                C[3]+=1
            else:
                C[4]+=1
        out.append((part,*C))
    return tuple(out)


def candidate_pairings(E,k):
    """For the degree-two case, return the actual pairings on all cells."""
    E=tuple(E)
    if len(E)!=2*k or any(sum(t[j]==i for t in E)!=2 for i in range(k) for j in range(3)):
        raise ValueError("the actual additive table must be degree two")
    return tuple(tuple(tuple(j for j,t in enumerate(E) if t[i]==r)
                       for r in range(k)) for i in range(3))


EXAMPLE=((0,5,3,9,6,1),(1,12,2,10,9,0),(11,7,12,9,13,6))


NEAR_MATCH=((5,1,6),(6,0,7),(1,9,9),(9,2,11),(0,12,12),(3,10,13))


def projected_sites(table):
    """One p-optimal site per (x,y,s) target triple, for every finite p>=1."""
    out=[]
    for x,y,z in table:
        x,y,z=F(x),F(y),F(z)
        δ=x+y-z
        out.append((x-δ/3,y-δ/3))
    return tuple(out)


if __name__=="__main__":
    for n in (2,3,4,5):
        print(n,classify_small(n))
    E=triples(*EXAMPLE)
    print("actual cells",E)
    print("components with odd-cycle flag:",bipartite(candidate_pairings(E,6),12)[1])
