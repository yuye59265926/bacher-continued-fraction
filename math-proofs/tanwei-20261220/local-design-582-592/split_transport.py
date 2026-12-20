"""Exact four-point coupled transports and an explicit fractional design.

The independent split-marginal layer only needs Python's standard library.
The compiling layer takes an explicitly supplied (23,7,4) Witt reference.
"""
from fractions import Fraction as Q
from itertools import permutations


def mask(I):
    return sum(1<<i for i in I)


def chi(i,x):
    return 1-2*((i&x).bit_count()%2)


PLUS={mask(x for x in range(4) if chi(i,x)==1):(i-1,1) for i in (1,2,3)}
PAIRS=tuple(sorted(set(PLUS)|{15^a for a in PLUS}))
PART={a:(PLUS[a] if a in PLUS else (PLUS[15^a][0],-1)) for a in PAIRS}
PERMS=tuple(permutations(range(4)))


def perm_action(a,p):
    return mask(p[x] for x in range(4) if a>>x&1)


def point_table(T):
    return tuple(tuple((1+sum(chi(i+1,x)*T[i][j]*chi(j+1,y)
                             for i in range(3) for j in range(3)))/Q(4)
                       for y in range(4)) for x in range(4))


def split_table(T,M):
    S={}
    for a,(i,s) in PART.items():
        for b,(j,t) in PART.items():
            S[a,b]=(M[i][j]+s*t*T[i][j])/Q(2)
    return S


def perm_data(p):
    if sorted(p)!=list(range(4)):
        raise ValueError("expected a permutation of four labels")
    P=tuple(tuple(Q(p[x]==y) for y in range(4)) for x in range(4))
    mapping=[(i,*PART[perm_action(a,p)]) for a,(i,s) in PLUS.items()]
    T=tuple(tuple(Q(next(v for a,b,v in mapping if a==i and b==j)
                    if any(a==i and b==j for a,b,v in mapping) else 0)
                  for j in range(3)) for i in range(3))
    M=tuple(tuple(abs(z) for z in row) for row in T)
    return P,T,M


def admissible(T,M):
    if any(sum(row)!=1 for row in M) or any(sum(row)!=1 for row in zip(*M)):
        return False
    return (all(abs(T[i][j])<=M[i][j] for i in range(3) for j in range(3))
            and all(x>=0 for row in point_table(T) for x in row))


def compile_weights(W,F,T,M):
    """Compile nonnegative moment data on a four-point patch of a Witt input."""
    if len(F)!=4 or len(set(F))!=4 or not admissible(T,M):
        raise ValueError("invalid patch or transition data")
    P=point_table(T)
    S=split_table(T,M)
    patch=mask(F)
    out={}
    for B in W:
        f=mask(i for i,x in enumerate(F) if B>>x&1)
        u=f.bit_count()
        if u in (0,4):
            if B in out:
                raise ValueError("duplicated group")
            out[B]=Q(1,253)
            continue
        for g in range(16):
            if g.bit_count()!=u:
                continue
            if u==2:
                q=S[f,g]
            else:
                h,j=(f,g) if u==1 else (15^f,15^g)
                q=P[h.bit_length()-1][j.bit_length()-1]
            C=(B&~patch)|mask(x for i,x in enumerate(F) if g>>i&1)
            if C in out:
                raise ValueError("duplicated group")
            out[C]=Q(q)/253
    return {k:q for k,q in out.items() if q}


def fractional_vertex():
    T=tuple(tuple(Q(-1,3) if i==j else Q(0) for j in range(3)) for i in range(3))
    M=tuple(tuple(Q(1,3) if i==j else Q(2,3) if j==(i+1)%3 else Q(0)
                  for j in range(3)) for i in range(3))
    return T,M


def directed_separation(P,M):
    """Nonnegative on every joint mixture of actual permutations."""
    return (3*sum(P[x][x] for x in range(4))+
            sum(M[i][(i-1)%3]-M[i][(i+1)%3] for i in range(3)))


def closest_mixture():
    """A rational mixture attaining the 1/9 max-entry distance to the witness."""
    V=[p for p in PERMS if any(p==tuple(x^a for x in range(4)) for a in (1,2,3))]
    S=[p for p in PERMS if all(p[x]!=x for x in range(4)) and
       any(p[p[x]]!=x for x in range(4))]
    C=[p for p in PERMS if all(perm_data(p)[2][i][(i+1)%3] for i in range(3))]
    return {p:Q(2,9)/len(V) for p in V}|{p:Q(1,3)/len(S) for p in S}|{
            p:Q(4,9)/len(C) for p in C}


def joint_mixture(weights):
    accP=[[Q(0)]*4 for _ in range(4)]
    accM=[[Q(0)]*3 for _ in range(3)]
    for p,w in weights.items():
        P,_,M=perm_data(p)
        for i in range(4):
            for j in range(4):
                accP[i][j]+=w*P[i][j]
        for i in range(3):
            for j in range(3):
                accM[i][j]+=w*M[i][j]
    return tuple(map(tuple,accP)),tuple(map(tuple,accM))


def index_two_decomposition(T,M):
    """Certificate finder for half-integral P,Q, based on 300 pairs."""
    P=point_table(T); R=split_table(T,M)
    if not admissible(T,M) or any((2*q).denominator!=1 for row in P for q in row):
        raise ValueError("not an admissible index-two point table")
    if any((2*q).denominator!=1 for q in R.values()):
        raise ValueError("pair table is not half-integral")
    library={p:perm_data(p)[1:] for p in PERMS}
    for p,q in combinations_with_replacement_perms():
        a,b=library[p]; c,d=library[q]
        if all(a[i][j]+c[i][j]==2*T[i][j] and b[i][j]+d[i][j]==2*M[i][j]
               for i in range(3) for j in range(3)):
            return p,q
    raise ArithmeticError("index-two decomposition failed")


def combinations_with_replacement_perms():
    for i,p in enumerate(PERMS):
        for q in PERMS[i:]:
            yield p,q


if __name__=="__main__":
    T,M=fractional_vertex()
    print("fractional point marginal",point_table(T))
    print("directed permutation-hull separation",directed_separation(point_table(T),M))
