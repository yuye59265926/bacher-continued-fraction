"""A420: exact inertia of tree-distance-polynomial Gram restrictions.

Arguments to tree_inertia: edge triples (u,v,nonnegative rational length),
distinct marked vertices, coefficients (0,p_1,...,p_d), rational shift.
Default shift is relative to Euclidean norm on the zero-sum marked space.
Returns (#positive,#negative,#zero), optionally with local audit counters.
No distance matrix is assembled; exact arithmetic cost O(d^3 |V|).
"""
from fractions import Fraction as Q
from math import comb


def rooted_binary(edges, marks):
    # Root at a marked vertex; auxiliary zero edges only organize high degree.
    marks=tuple(marks)
    if not marks or len(set(marks))!=len(marks):
        raise ValueError("nonempty distinct marks needed")
    E=[(u,v,Q(w)) for u,v,w in edges]
    ix={}
    for u in marks:
        ix.setdefault(u,len(ix))
    for u,v,w in E:
        ix.setdefault(u,len(ix)); ix.setdefault(v,len(ix))
        if u==v or w<0:
            raise ValueError("no loops or negative lengths")
    n=len(ix)
    if len(E)!=n-1:
        raise ValueError("expected a tree")
    adj=[[] for _ in ix]
    for u,v,w in E:
        i,j=ix[u],ix[v]
        adj[i].append((j,w)); adj[j].append((i,w))
    children=[[] for _ in ix]
    lp=[Q(0)]*n
    seen={0}; todo=[0]
    while todo:
        v=todo.pop()
        for w,l in adj[v]:
            if w not in seen:
                seen.add(w); todo.append(w)
                children[v].append((w,l)); lp[w]=l
    if len(seen)!=n:
        raise ValueError("expected a connected tree")
    for i in range(n):
        c=children[i]
        if len(c)>2:
            v=i
            for j in range(len(c)-2):
                w=len(children)
                children.append([]); lp.append(Q(0))
                children[v]=[c[j],(w,Q(0))]
                v=w
            children[v]=c[-2:]
    order=[]; todo=[0]
    while todo:
        v=todo.pop()
        order.append(v)
        todo.extend(w for w,_ in children[v])
    return children,lp,list(reversed(order)),set(range(1,len(marks)))


def _zeros(n):
    return [[Q(0) for _ in range(n)] for _ in range(n)]


def _audit():
    return dict(one=0,two=0,zero=0,fronts=0,max_front=0,radical_rows=0)


def _reduce(A,b,counts,stats):
    """Congruence elimination with first b variables never pivoted."""
    stats["fronts"]+=1
    stats["max_front"]=max(stats["max_front"],len(A))
    while len(A)>b:
        n=len(A)
        j=next((i for i in range(b,n) if A[i][i]),None)
        if j is not None:
            piv=A[j][j]
            counts[0 if piv>0 else 1]+=1; stats["one"]+=1
            R=[i for i in range(n) if i!=j]
            v=[A[i][j]/piv for i in R]
            A=[[A[i][l]-x*A[j][l] for l in R] for i,x in zip(R,v)]
            continue
        ij=next(((i,j) for i in range(b,n) for j in range(b,i)
                 if A[i][j]),None)
        if ij is not None:
            i,j=ij
            piv=A[i][j]
            counts[0]+=1; counts[1]+=1; stats["two"]+=1
            R=[k for k in range(n) if k not in (i,j)]
            x=[A[k][i]/piv for k in R]; y=[A[k][j]/piv for k in R]
            A=[[A[k][l]-u*A[j][l]-v*A[i][l] for l in R]
               for k,u,v in zip(R,x,y)]
            continue
        # All remaining interior-interior entries are zero. Keep only an
        # independent set of its couplings to the boundary (no fake pivots).
        keep=list(range(b)); basis=[]
        for i in range(b,n):
            row=A[i][:b]
            for j,w in basis:
                if row[j]:
                    m=row[j]
                    row=[x-m*y for x,y in zip(row,w)]
            j=next((j for j,y in enumerate(row) if y),None)
            if j is not None:
                m=row[j]
                basis.append((j,[x/m for x in row])); keep.append(i)
        dropped=n-len(keep)
        counts[2]+=dropped; stats["zero"]+=dropped
        stats["radical_rows"]+=len(basis)
        return [[A[i][j] for j in keep] for i in keep]
    return A


def tree_inertia(edges,marks,coeff=(0,0,1),shift=0,*,centered=True,audit=False):
    """Inertia of -z'P(d)z/2 - shift*||z||^2 on sum z=0.

    centered=False means the shift norm omits the first mark, i.e. shift of
    the ordinary anchored Gram in the remaining coordinates. At shift=0
    both conventions give the same inertia. P(0) must be zero.
    """
    P=list(map(Q,coeff))
    if not P or P[0]:
        raise ValueError("P(0) must be zero")
    while len(P)>2 and not P[-1]: P.pop()
    if len(P)==1: P.append(Q(0))
    p=len(P)-1
    children,lp,order,marked=rooted_binary(edges,marks)
    shift=Q(shift)
    out={}
    counts=[0,0,0]; stats=_audit()
    for v in order:
        fronts=[(l,out.pop(w)) for w,l in children[v]]
        has_x=v in marked
        size=2*p+has_x+sum(len(B) for _,B in fronts)
        A=_zeros(size)
        ell=lp[v]; powers=[(2*ell)**j for j in range(p+1)]
        e=[sum(P[j]*comb(j,k)*powers[j-k] for j in range(k+1,p+1))
           for k in range(p)]
        for k in range(p):
            for l in range(p-k):
                A[k][l]=Q(comb(k+l,k),2)*e[k+l]
        if v==0:
            for k in range(1,p):
                for l in range(1,min(p,p+1-k)):
                    A[k][l]-=Q(comb(k+l,k),2)*P[k+l]
            if centered:
                A[0][0]-=shift
        for k in range(p):
            A[k][p+k]=A[p+k][k]=Q(1)
        if has_x:
            A[2*p][2*p]=-shift
            A[2*p][p]=A[p][2*p]=Q(-1)
        off=2*p+has_x
        for ell,B in fronts:
            for i,row in enumerate(B):
                for j,w in enumerate(row):
                    A[off+i][off+j]=w
            powers=[ell**j for j in range(p)]
            for k in range(p):
                for j in range(k+1):
                    w=-comb(k,j)*powers[k-j]
                    A[p+k][off+j]=A[off+j][p+k]=w
            off+=len(B)
        out[v]=_reduce(A,p if v else 0,counts,stats)
    # Constraints are independent, so exactly m hyperbolic pairs are auxiliary.
    m=p*len(children)
    I=(counts[0]-m,counts[1]-m,counts[2])
    if min(I)<0 or sum(I)!=len(marked):
        raise ArithmeticError("KKT inertia accounting is inconsistent")
    return (I,stats) if audit else I


def additive_inertia(edges,marks,a):
    """True shift-zero inertia of off-diagonal distances (d+a)^2, a>=0."""
    a=Q(a)
    if a<0: raise ValueError("nonnegative additive constant")
    return tree_inertia(edges,marks,(0,2*a,1),-a*a/2)


def additive_bracket(edges,marks,width=Q(1,1000)):
    """Exact bracket for smallest common addend to get Euclidean distance."""
    edges=tuple(edges); marks=tuple(marks); width=Q(width)
    if width<=0: raise ValueError("positive width")
    a,b=Q(0),Q(len(marks)-1)*sum(Q(v[2]) for v in edges)
    if additive_inertia(edges,marks,a)[1]==0:
        return a,a
    assert b>0 and additive_inertia(edges,marks,b)[1]==0
    while b-a>width:
        m=(a+b)/2
        I=additive_inertia(edges,marks,m)
        if I[1]>0:
            a=m
        elif I[2]>0:
            return m,m
        else:
            b=m
    return a,b


if __name__=="__main__":
    edges=[("root",i,Q(1) if i<5 else Q(1,4)) for i in range(10)]
    marks=range(10)
    for a in (Q(1,5),Q(1,4),Q(3,10)):
        print(a,additive_inertia(edges,marks,a))
    print("bracket",additive_bracket(edges,marks))
