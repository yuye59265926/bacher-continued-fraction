"""Exceptional five-point Witt transport slice, exact standard-library tools.

Matrices have tuple rows. Pair labels are lexicographic pairs from 0..4.
The complete rank certificate in the companion replay uses local_design_atlas.
"""
from fractions import Fraction as Q
from itertools import combinations

PAIRS=tuple(combinations(range(5),2))
INDEX={a:i for i,a in enumerate(PAIRS)}


def zeros(r,c):
    return tuple(tuple(Q(0) for j in range(c)) for i in range(r))


def eye(r):
    return tuple(tuple(Q(i==j) for j in range(r)) for i in range(r))


def add(A,B):
    return tuple(tuple(a+b for a,b in zip(x,y)) for x,y in zip(A,B))


def mul(s,A):
    return tuple(tuple(s*a for a in x) for x in A)


def prod(A,B):
    return tuple(tuple(sum(a*b for a,b in zip(x,y)) for y in zip(*B)) for x in A)


def tr(A):
    return tuple(zip(*A))


def outer(u,v):
    return tuple(tuple(x*y for y in v) for x in u)


def delta(n,i,j):
    return tuple(Q(x==i)-Q(x==j) for x in range(n))


H=tuple(tuple(Q(i in A) for i in range(5)) for A in PAIRS)
K=tuple(tuple(Q(not set(A)&set(B)) for B in PAIRS) for A in PAIRS)
KI=tuple(tuple((K[i][j]+(i==j)-Q(1,3))/2 for j in range(10)) for i in range(10))


def nullspace(A):
    """Exact basis of a small rational matrix's right kernel."""
    A=[list(map(Q,row)) for row in A]
    cols=len(A[0])
    h=0; piv=[]
    for j in range(cols):
        cand=next((i for i in range(h,len(A)) if A[i][j]),None)
        if cand is None:
            continue
        A[h],A[cand]=A[cand],A[h]
        b=A[h][j]
        A[h]=[x/b for x in A[h]]
        for i in range(len(A)):
            if i!=h and A[i][j]:
                c=A[i][j]
                A[i]=[x-c*y for x,y in zip(A[i],A[h])]
        piv.append(j)
        h+=1
    out=[]
    for j in range(cols):
        if j in piv:
            continue
        v=[Q(x==j) for x in range(cols)]
        for i,d in enumerate(piv):
            v[d]=-A[i][j]
        out.append(tuple(v))
    return tuple(out)


def dim81_directions():
    """Return homogeneous (P,N,D) data for the 81 affine directions."""
    pt=tuple(delta(5,x,4) for x in range(4))
    hp=nullspace(tr(H))
    for x in pt:
        for y in pt:
            P=outer(x,y)
            yield P,mul(Q(1,3),prod(prod(H,P),tr(H))),zeros(10,10)
    for i in range(9):
        for y in hp:
            yield zeros(5,5),outer(delta(10,i,9),y),zeros(10,10)
    for x in pt:
        for y in hp:
            v=tuple(sum(a*b for a,b in zip(r,x)) for r in H)
            yield zeros(5,5),zeros(10,10),outer(v,y)


def branches(N,D):
    return add(N,D),add(N,mul(-1,D)),prod(prod(K,N),KI)


def bits(T):
    while T:
        x=T&-T
        yield x.bit_length()-1
        T^=x


def mask(I):
    return sum(1<<i for i in I)


def pack(F,T):
    return tuple(j for j,i in enumerate(F) if T>>i&1)


def groups(W,F):
    """Map each candidate block to fixed, point, alpha/beta or triple table."""
    F=tuple(F)
    g=mask(F)
    old=tuple(B for B in W if B&g==g)
    if len(F)!=5 or len(set(F))!=5 or len(old)!=1:
        raise ValueError("need five points inside a reference heptad")
    a,b=tuple(bits(old[0]^g))
    U={}
    for B in W:
        J=pack(F,B)
        n=len(J)
        if n in (0,5):
            U[B]=(0,0,0)
            continue
        for I in combinations(range(5),n):
            C=(B&~g)|mask(F[i] for i in I)
            if C in U:
                raise ValueError("variant groups are not disjoint")
            if n==1:
                U[C]=(1,J[0],I[0])
            elif n==2:
                U[C]=(2 if B>>a&1 else 3,INDEX[J],INDEX[I])
            elif n==3:
                U[C]=(4,INDEX[tuple(i for i in range(5) if i not in J)],
                         INDEX[tuple(i for i in range(5) if i not in I)])
            else:
                raise ValueError("unexpected four-hit old block")
    return U


def compile_slice(U,P,N,D,homogeneous=False):
    """Construct weights. For a design, divide returned entries by 253.

    This is a parametrization, not an automatic feasibility checker.
    A genuine input needs the compatible P,N,D from the theorem and the
    returned weights must be nonnegative. Homogeneous mode is for directions.
    """
    tables=(None,P,*branches(N,D))
    return {T:(tables[h][i][j] if h else Q(not homogeneous))
            for T,(h,i,j) in U.items()}


def flex_basis(tau):
    """Alternatives to same-phase two-set rows: opposite and clumped."""
    F=[]; R=[]
    for i,(a,b) in enumerate(PAIRS):
        if len({a,b,tau[a],tau[b]})!=4:
            continue
        F.append(i)
        same=((a,b),(tau[a],tau[b]))
        alt=(((a,tau[b]),(tau[a],b)),((a,tau[a]),(b,tau[b])))
        for E in alt:
            M=[list(x) for x in zeros(10,10)]
            for A in same:
                M[i][INDEX[tuple(sorted(A))]]-=1
            for A in E:
                M[i][INDEX[tuple(sorted(A))]]+=1
            R.append(tuple(map(tuple,M)))
    return tuple(F),tuple(R)


def two_matching_columns(tau):
    """Integer columns cutting out the three pair-kernel deviations."""
    F,R=flex_basis(tau)
    z=zeros(10,10)
    HHT=prod(H,tr(H))
    def flat(M):return tuple(x for row in M for x in row)
    ans=[]
    for t in range(3):
        for M in R:
            X,Y,Z=[M if s==t else z for s in range(3)]
            diff=add(X,mul(-1,Y))
            A=add(mul(2,Z),mul(-1,prod(K,add(X,Y))))
            B=add(mul(3,diff),mul(-1,prod(HHT,diff)))
            ans.append(flat(A)+flat(B))
    return F,tuple(ans)


def explicit_fractional_parameters():
    """New alpha/beta modes, not a mixture of five-point permutations."""
    P=tuple((Q(1,5),)*5 for _ in range(5))
    N=tuple((Q(1,10),)*10 for _ in range(10))
    w=tuple(H[i][0]-H[i][1] for i in range(10))
    z=[Q(0)]*10
    for A,s in (((0,1),1),((1,2),-1),((2,3),1),((0,3),-1)):
        z[INDEX[A]]=s
    return P,N,mul(Q(1,10),outer(w,z))


if __name__=="__main__":
    print("affine directions:",len(tuple(dim81_directions())))
    print("small two-matching certificate columns for a 5-cycle:",
          len(two_matching_columns((1,2,3,4,0))[1]))
