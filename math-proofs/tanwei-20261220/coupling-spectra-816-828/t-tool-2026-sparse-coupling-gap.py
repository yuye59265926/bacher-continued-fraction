"""A340: rational separator certificates for finite bipartite couplings.

The masses are joint probabilities; row/column sums must be positive and
sum to one. Standard library. The absolute tree cap assumes uniform rows
and at most m+n-1 positive cells, not a number of permitted split columns.
"""
from fractions import Fraction as Q
from itertools import combinations


def f(x):
    if not isinstance(x, (int, str, Q)):
        raise TypeError("use exact input masses")
    return Q(x)


def unpack(P):
    P=tuple(tuple(map(f,row)) for row in P)
    if len(P)<2 or not P[0] or any(len(row)!=len(P[0]) or min(row)<0 for row in P):
        raise ValueError("expected a nonnegative joint table with >=2 rows")
    p=tuple(map(sum,P))
    q=tuple(map(sum,zip(*P)))
    if sum(p)!=1 or min(p)<=0 or min(q)<=0:
        raise ValueError("positive probability marginals required")
    return P,p,q


def branch_certificate(P, removed=()):
    """Best two-branch Rayleigh witness for a specified row separator.
    Returns None or (upper_bound, centered_row_vector, branch_data).
    branch_data = [(row indices, row mass, crossing coefficient), ...].
    Also works when the support has cycles or the row masses are unequal.
    """
    P,p,q=unpack(P)
    m,n=len(p),len(q)
    S=set(removed)
    if any(not isinstance(i,int) or not 0<=i<m for i in S):
        raise ValueError("invalid removed row")
    U=tuple(i for i in range(m) if i not in S)
    parent={i:i for i in U}

    def root(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]]
            i=parent[i]
        return i

    cols=[]
    for j in range(n):
        col=tuple(i for i in U if P[i][j]>0)
        cols.append(col)
        if col:
            for i in col[1:]:
                parent[root(i)]=root(col[0])
    branches={}
    for i in U:
        branches.setdefault(root(i),[]).append(i)
    if len(branches)<2:
        return None
    w={x:Q(0) for x in branches}
    for j,C in enumerate(cols):
        if C:
            left=sum(P[i][j] for i in C)
            w[root(C[0])]+=left*(q[j]-left)/q[j]
    B=tuple((tuple(C),sum(p[i] for i in C),w[x]) for x,C in branches.items())
    best=None
    for (A,a,x),(C,c,y) in combinations(B,2):
        val=(c*c*x+a*a*y)/(a*c*(a+c))
        if best is None or val<best[0]:
            v=tuple(c if i in A else -a if i in C else Q(0) for i in range(m))
            best=(val,v,B)
    return best


def gap_form(P,v):
    """Return exact Rayleigh ratio, with a supplied centered nonzero v."""
    P,p,q=unpack(P)
    v=tuple(map(f,v))
    if len(v)!=len(p) or not any(v) or sum(x*y for x,y in zip(p,v)):
        raise ValueError("need a nonzero p-centered vector")
    a=sum(x*y*y for x,y in zip(p,v))
    return 1-sum(sum(P[i][j]*v[i] for i in range(len(p)))**2/q[j]
                 for j in range(len(q)))/a


def tree_cap(P):
    """Bound plus equality class for uniform rows at minimal support budget.
    Returns a dictionary. 'single_split' means one split column with full row support.
    """
    P,p,q=unpack(P)
    m,n=len(p),len(q)
    if len(set(p))!=1:
        raise ValueError("uniform row law required for tree_cap")
    if sum(x>0 for row in P for x in row)>m+n-1:
        raise ValueError("support exceeds tree budget")
    cap=max(q)
    upper=max(cap,m*cap/4)
    B=branch_certificate(P)
    if B is not None:
        return dict(universal=upper, upper=Q(0), witness=B[1], kind="disconnected",
                    equality=False)
    split=[j for j in range(n) if sum(P[i][j]>0 for i in range(m))>=2]
    if len(split)==1:
        j=split[0]
        b=tuple(row[j] for row in P)
        trace=(m*q[j]-m*sum(x*x for x in b)/q[j])/(m-1)
        return dict(universal=upper, upper=trace, witness=None,kind="single_split",
                    equality=(cap==upper and q[j]==cap and len(set(b))==1))
    pool=[u for i in range(m) if (u:=branch_certificate(P,(i,))) is not None]
    bound,v,_=min(pool,key=lambda x:x[0])
    return dict(universal=upper,upper=bound,witness=v,kind="many_split",
                equality=(bound==upper))


def sharp_pair(m,cap):
    """Same marginals, two sharp tables (one mixed column vs balanced star).
    m>=5, 0<cap<=2/(m(m-1)); output may be large for tiny cap.
    Returns (single-column table, star table).
    """
    C=f(cap)
    if m<5 or not 0<C<=Q(2,m*(m-1)):
        raise ValueError("sharp_pair expects m>=5 and small positive cap")
    p=Q(1,m)
    s=[p-C/m-(C if i<m-2 else 0) for i in range(m)]
    t=[p-(m-1)*C/2]+[p-C/2]*(m-1)
    X=[[Q(0)]*(m-1) for _ in range(m)]
    Y=[[Q(0)]*(m-1) for _ in range(m)]
    for i in range(m):
        X[i][0]=C/m
    for j in range(1,m-1):
        X[j-1][j]=C
    for j in range(m-1):
        Y[0][j]=Y[j+1][j]=C/2
    i=j=0
    while True:
        while i<m and not s[i]:
            i+=1
        while j<m and not t[j]:
            j+=1
        if i==m:
            assert j==m
            break
        x=min(s[i],t[j],C)
        s[i]-=x
        t[j]-=x
        for k in range(m):
            X[k].append(x if k==i else Q(0))
            Y[k].append(x if k==j else Q(0))
    return tuple(map(tuple,X)),tuple(map(tuple,Y))


def balanced_cycle(m,alpha="1/2"):
    """m by m uniform cycle with alternating edge weights."""
    x=f(alpha)
    if m<2 or not 0<x<1:
        raise ValueError("m>=2 and alpha in (0,1)")
    return tuple(tuple(x/m if j==i else (1-x)/m if j==(i+1)%m else Q(0)
                       for j in range(m)) for i in range(m))


def even_three_partition(sizes,B):
    """Make an even >=4 bin count by adding forced residue-2 triples."""
    a=tuple(sizes)
    k,rem=divmod(len(a),3)
    if (rem or k<1 or not isinstance(B,int) or B<=0 or sum(a)!=k*B
            or any(not isinstance(x,int) or not B<4*x<2*B for x in a)):
        raise ValueError("not a canonical 3-partition instance")
    if k>=4 and k%2==0:
        return a,B
    k1=max(4,k+(k%2))
    Z=100*B
    v,r=divmod(Z-1,3)
    triple=tuple(6*(v+(i<r))+2 for i in range(3))
    return tuple(600*x for x in a)+triple*(k1-k),6*Z


def sharpness_instance(sizes,B):
    """Return (p,q,edge_budget,target_gap) for equality NP-hardness."""
    a,B=even_three_partition(sizes,B)
    k=len(a)//3
    m=k+1
    C=Q(2,m*k)
    q=(C,)*(k*k//2)+tuple(C*x/(2*B) for x in a)
    p=(Q(1,m),)*m
    return p,q,m+len(q)-1,m*C/4


def star_from_groups(sizes,B,groups):
    """Build a YES witness for an already even >=4 3-partition instance.
    groups must partition item indices into equal-total bins.
    """
    a=tuple(sizes)
    a1,B1=even_three_partition(a,B)
    if a1!=a or B1!=B:
        raise ValueError("provide already even >=4 instance")
    k=len(a)//3
    groups=tuple(tuple(g) for g in groups)
    if (len(groups)!=k or sorted(x for g in groups for x in g)!=list(range(len(a)))
            or any(sum(a[x] for x in g)!=B for g in groups)):
        raise ValueError("invalid 3-partition witness")
    p,q,_,_=sharpness_instance(a,B)
    C=q[0]
    T=[[Q(0)]*len(q) for _ in p]
    j=k
    for i,g in enumerate(groups,1):
        T[0][i-1]=T[i][i-1]=C/2
        for _ in range(k//2-1):
            T[i][j]=C
            j+=1
        for x in g:
            T[i][k*k//2+x]=q[k*k//2+x]
    return tuple(map(tuple,T))
