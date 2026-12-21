"""A423. Exact quadratic shape-polytope certification over Q(sqrt(3)).

Reusable: min_product tests a small quadratic form on a product of
simplices via exact support-stationarity; cover applies degree-two
Bernstein controls on a supplied simplicial cover using edge bisection.
An unresolved mixed control is not a physical counterexample.
Example: run this file to certify the four-terminal tree Cailliez cap.
"""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product


class K:
    """Exact a+b*sqrt(3), a,b rational."""
    __slots__=("a","b")
    def __init__(self,a=0,b=0):
        if isinstance(a,K):
            self.a=a.a; self.b=a.b+Q(b)
        else:
            self.a=Q(a); self.b=Q(b)
    def __repr__(self):
        return "K(%s,%s)"%(self.a,self.b)
    def __neg__(self):
        return K(-self.a,-self.b)
    def __add__(self,y):
        y=K(y); return K(self.a+y.a,self.b+y.b)
    __radd__=__add__
    def __sub__(self,y):
        return self+-K(y)
    def __rsub__(self,y):
        return K(y)+(-self)
    def __mul__(self,y):
        y=K(y); return K(self.a*y.a+3*self.b*y.b,self.a*y.b+self.b*y.a)
    __rmul__=__mul__
    def __truediv__(self,y):
        y=K(y); d=y.a*y.a-3*y.b*y.b
        return (self*K(y.a,-y.b))*K(1/d)
    def __rtruediv__(self,y):
        return K(y)/self
    def __bool__(self):
        return bool(self.a or self.b)
    def sign(self):
        a,b=self.a,self.b
        if not a:return (b>0)-(b<0)
        if not b or (a>0)==(b>0):return (a>0)-(a<0)
        d=a*a-3*b*b
        return ((a>0)-(a<0))*((d>0)-(d<0))
    def __eq__(self,y):
        y=K(y)
        return self.a==y.a and self.b==y.b
    def __lt__(self,y):
        return (self-y).sign()<0
    def __le__(self,y):
        return (self-y).sign()<=0
    def __gt__(self,y):
        return (self-y).sign()>0
    def __ge__(self,y):
        return (self-y).sign()>=0


def linear_solve(A,b):
    """Invertible square solve in K; None for every singular system."""
    n=len(A)
    H=[[K(x) for x in row]+[K(r)] for row,r in zip(A,b)]
    for j in range(n):
        i=next((i for i in range(j,n) if H[i][j]),None)
        if i is None:return None
        H[i],H[j]=H[j],H[i]
        t=H[j][j]
        H[j]=[u/t for u in H[j]]
        for i in range(n):
            if i==j:continue
            t=H[i][j]
            if t:
                H[i]=[a-t*x for a,x in zip(H[i],H[j])]
    return [row[-1] for row in H]


def min_product(M,groups):
    """Exact min w'Mw on the product of probability simplexes.
    
    groups is a partition of range(len(M)) into nonempty index tuples.
    Returns (min, one full feasible weight tuple). Singular interior
    stationary systems may be skipped by the boundary argument in #900.
    """
    n=len(M); groups=tuple(tuple(g) for g in groups)
    if not groups or any(not g for g in groups): raise ValueError("empty group")
    if sorted(i for g in groups for i in g)!=list(range(n)):
        raise ValueError("partition does not match matrix size")
    if any(len(row)!=n for row in M): raise ValueError("expected square matrix")
    M=tuple(tuple(K(x) for x in row) for row in M)
    if any(M[i][j]!=M[j][i] for i in range(n) for j in range(i)):
        raise ValueError("expected symmetric matrix")
    options=[tuple(s for k in range(1,len(g)+1) for s in combinations(g,k))
             for g in groups]
    best=None
    for active in product(*options):
        I=tuple(i for g in active for i in g); m=len(I); g=len(active)
        i_to_owner={i:k for k,grp in enumerate(active) for i in grp}
        if m==g:
            values=[K(1)]*m
        else:
            A=[[M[i][j] for j in I]+[-int(i_to_owner[i]==k) for k in range(g)]
              for i in I]
            A.extend([[int(i_to_owner[i]==k) for i in I]+[0]*g for k in range(g)])
            w=linear_solve(A,[0]*m+[1]*g)
            if w is None or any(t<0 for t in w[:m]):
                continue
            values=w[:m]
        v=sum(x*y*M[i][j] for x,i in zip(values,I) for y,j in zip(values,I))
        if best is None or v<best[0]:
            W=[K(0)]*n
            for i,x in zip(I,values): W[i]=x
            best=(v,tuple(W))
    return best


def cover(simplices, mixed_matrix, groups, max_depth=16):
    """Exact shape-Bernstein coverage using caller supplied valid simplices.

    mixed_matrix(u,v) is symmetric in its two shape vertices. A diagonal
    negative control is a genuine violation. A mixed failure at depth cap
    is unresolved, not a violation. Caller proves coverage and expansion.
    """
    groups=tuple(tuple(g) for g in groups)
    cache={}; diag_zero=set(); by_seed=[]
    def mixed(u,v):
        key=(u,v) if u<=v else (v,u)
        if key not in cache:
            cache[key]=min_product(mixed_matrix(*key),groups)
            if u==v and not cache[key][0]:
                diag_zero.add(u)
        return cache[key]
    for root in simplices:
        root=tuple(tuple(map(Q,v)) for v in root)
        if not root or any(len(v)!=len(root[0]) for v in root):
            raise ValueError("bad simplex")
        stack=[(0,root)]; nodes=leaves=depth=0
        while stack:
            t,V=stack.pop(); nodes+=1; depth=max(t,depth)
            bad=False
            for i,j in combinations_with_replacement(range(len(V)),2):
                val,w=mixed(V[i],V[j])
                if val<0:
                    if i==j:
                        return {"status":"negative_vertex","vertex":V[i],
                                "weight":w,"value":val}
                    bad=True
            if not bad:
                leaves+=1
                continue
            if t>=max_depth:
                return {"status":"unresolved","simplex":V,"depth":t}
            i,j=max(combinations(range(len(V)),2),key=lambda s:
                    sum((a-b)**2 for a,b in zip(V[s[0]],V[s[1]])))
            mid=tuple((a+b)/2 for a,b in zip(V[i],V[j]))
            W=list(V);W[i]=mid
            X=list(V);X[j]=mid
            stack.extend(((t+1,tuple(W)),(t+1,tuple(X))))
        by_seed.append((nodes,leaves,depth))
    return {"status":"complete","counts":tuple(by_seed),
            "mixed_controls":len(cache),"zero_diagonals":tuple(sorted(diag_zero))}


C=K(Q(-1,2),Q(1,2))
O=(0,0,0,0)
A0=(2,0,0,0)
A1=(2,0,0,2)
B=(0,2,0,0)
D=(0,0,2,0)
S0=(1,1,1,0)
S1=(1,1,1,1)
TRIPOD=((O,A0,A1,B,D),(A0,A1,S1,B,D),(A0,S0,S1,B,D))


def tripod_data(x):
    a,b,d,t=x
    return (a-t+C,b+t+C,d+t+C),((0,a+b+C,a+d+C),
             (a+b+C,0,b+d+C),(a+d+C,b+d+C,0))


def tripod_mixed(u,v):
    r,A=tripod_data(u);s,B=tripod_data(v)
    k=[x*y for x,y in zip(r,s)]
    return [[(k[i]+k[j]-A[i][j]*B[i][j])/2 for j in range(3)] for i in range(3)]


def four_tree_certificate(max_depth=16):
    return cover(TRIPOD,tripod_mixed,((0,1,2),),max_depth)


if __name__=="__main__":
    print(four_tree_certificate())
