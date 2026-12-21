"""A353 | exact rational certificates for parallel two-terminal inverse ER.

Local block: (vertex_count, edges, external_conductance). Vertices 0,1 are
the common terminals. Each edge is (u,v,observed_effective_resistance,
candidate_conductance). The original graph is simple and excludes (0,1).
local checks grounded inverse KKT exactly, including unused edges. glue
checks shared port T and sum of port fractions, certifying the unique
nonnegative solution and whether all original edge weights are positive.
It verifies candidates, not a general numerical optimizer. Special-profile
constructors for symmetric Wheatstone and equal two-edge paths are included.
Python standard library, independent from A352.
"""
from fractions import Fraction as F


def inverse(A):
    n=len(A)
    B=[list(row)+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
    for j in range(n):
        k=next((i for i in range(j,n) if B[i][j]),None)
        if k is None: raise ValueError("singular grounded network")
        B[j],B[k]=B[k],B[j]
        d=B[j][j]; B[j]=[x/d for x in B[j]]
        for i in range(n):
            if i==j or not B[i][j]: continue
            d=B[i][j]; B[i]=[x-d*y for x,y in zip(B[i],B[j])]
    return tuple(tuple(row[n:]) for row in B)


def network_er(n,weighted,queries):
    """Exact effective resistances, ground vertex n-1; weights conductances."""
    if type(n) is not int or n<2: raise ValueError("invalid graph size")
    L=[[F(0) for _ in range(n)] for _ in range(n)]
    for i,j,w in weighted:
        w=F(w)
        if not(0<=i<n and 0<=j<n and i!=j) or w<0:
            raise ValueError("invalid edge")
        L[i][i]+=w; L[j][j]+=w; L[i][j]-=w; L[j][i]-=w
    A=inverse([row[:-1] for row in L[:-1]])
    def x(i,j):
        return F(0) if i==n-1 or j==n-1 else A[i][j]
    return tuple(x(i,i)+x(j,j)-2*x(i,j) for i,j in queries)


def local(block):
    n,E,g=block; g=F(g)
    if type(n) is not int or n<3 or g<0: raise ValueError("invalid block")
    E=tuple((i,j,F(r),F(w)) for i,j,r,w in E)
    support=set(); adjacent=[[] for _ in range(n)]
    for i,j,r,w in E:
        u=tuple(sorted((i,j)))
        if (u==(0,1) or u in support or type(i) is not int or type(j) is not int
                or not(0<=i<n and 0<=j<n and i!=j) or r<=0 or w<0):
            raise ValueError("requires simple connected allowed block, no (0,1)")
        support.add(u)
        adjacent[i].append(j); adjacent[j].append(i)
    stack=[0]; seen={0}
    while stack:
        for j in adjacent[stack.pop()]:
            if j not in seen: seen.add(j); stack.append(j)
    if len(seen)!=n: raise ValueError("allowed support is disconnected")
    Q=[(i,j) for i,j,_,_ in E]+[(0,1)]
    R=network_er(n,[(i,j,w) for i,j,r,w in E]+[(0,1,g)],Q)
    for (i,j,r,w),er in zip(E,R):
        if (w>0 and er!=r) or (w==0 and er>r):
            raise ValueError(("KKT mismatch",i,j,r,w,er))
    T=R[-1]
    c=1/T-g
    assert T>0 and c>=0
    return {"block":(n,E,g),"T":T,"c":c,"fraction":T*c,
            "strict":all(w>0 for i,j,r,w in E),
            "effective":R[:-1]}


def glue(blocks):
    C=[local(B) for B in blocks]
    if len(C)<2: raise ValueError("require at least two blocks")
    T=C[0]["T"]
    if not all(B["T"]==T for B in C):
        raise ValueError("terminal resistance disagreement")
    if sum(B["fraction"] for B in C)!=1:
        raise ValueError("port fractions do not sum to 1")
    E=[]; n=2
    for d in C:
        N,W,g=d["block"]
        f=lambda j:j if j<2 else n+j-2
        E.extend((f(i),f(j),r,w) for i,j,r,w in W)
        n+=N-2
    return {"T":T,"n":n,"edges":tuple(E),"strict":all(B["strict"] for B in C),
            "profiles":tuple(C)}


def diamond(alpha,beta,T):
    """Observations alpha on four arms, beta on center; return certified-design input."""
    a,b,T=map(F,(alpha,beta,T))
    if min(a,b,T)<=0: raise ValueError("all observations and T must be positive")
    T0=(4*a-b)/2 if 3*b<4*a else 4*a/3
    if T>T0: raise ValueError("T above isolated block endpoint")
    if T<4*a-2*b:
        w=1/(4*a-T-b); p=1/b-w
    else:
        w=2/(4*a-T); p=F(0)
    g=1/T-w
    assert w>0 and p>=0 and g>=0
    return 4,((0,2,a,w),(1,2,a,w),(0,3,a,w),(1,3,a,w),(2,3,b,p)),g


def path2_equal(ell,T):
    ell,T=map(F,(ell,T))
    if not 0<T<=2*ell: raise ValueError("want 0<T<=2ell")
    w=2/(4*ell-T)
    g=1/T-w/2
    return 3,((0,2,ell,w),(1,2,ell,w)),g
