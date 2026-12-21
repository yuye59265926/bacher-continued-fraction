"""A436: squared tree-product metrics with a prescribed menu of splits.

Exact Fraction arithmetic. A split is specified by one side (iterable of labels),
canonically complemented so it does not contain label 0. A factor is
(weight, nonnegative edge-length vector indexed by the menu) with compatible
positive support; weight is absorbed as a square-root scale in that tree.
"""
from fractions import Fraction as F
from itertools import combinations


def symmetric(M,n=None,nonnegative=False):
    A=tuple(tuple(map(F,r)) for r in M)
    if n is None: n=len(A)
    if len(A)!=n or any(len(r)!=n for r in A):
        raise ValueError("wrong matrix size")
    if any(A[i][j]!=A[j][i] for i,j in combinations(range(n),2)):
        raise ValueError("matrix is not symmetric")
    if nonnegative and any(v<0 for row in A for v in row):
        raise ValueError("matrix has a negative entry")
    return A


def _solve(A,b):
    """Unique rational solution or None when the square matrix is singular."""
    n=len(b)
    W=[list(map(F,a))+[F(v)] for a,v in zip(A,b)]
    for j in range(n):
        i=next((i for i in range(j,n) if W[i][j]),None)
        if i is None: return None
        W[j],W[i]=W[i],W[j]
        z=W[j][j]; W[j]=[w/z for w in W[j]]
        for k in range(n):
            if k==j: continue
            z=W[k][j]
            if z: W[k]=[a-z*c for a,c in zip(W[k],W[j])]
    return tuple(r[-1] for r in W)


def psd(A):
    """Exact rational symmetric PSD via PSD-preserving Schur complements."""
    P=symmetric(A)
    while P:
        n=len(P)
        if any(P[i][i]<0 for i in range(n)): return False
        p=next((i for i in range(n) if P[i][i]>0),None)
        if p is None: return all(v==0 for r in P for v in r)
        I=[i for i in range(n) if i!=p]
        P=tuple(tuple(P[i][j]-P[i][p]*P[p][j]/P[p][p] for j in I) for i in I)
    return True


class Menu:
    def __init__(self,n,sides=None):
        if type(n) is not int or n<2:
            raise ValueError("n must be at least 2")
        self.n=n
        allbits=(1<<n)-1
        if sides is None:
            # All nonempty sides avoiding root label 0.
            C=tuple(range(2,1<<n,2))
        else:
            C=[]
            for S in sides:
                S=frozenset(S)
                if not S or len(S)==n or any(type(x) is not int or not 0<=x<n for x in S):
                    raise ValueError("split has invalid or empty side")
                m=sum(1<<x for x in S)
                C.append((allbits^m) if m&1 else m)
            if len(set(C))!=len(C):
                raise ValueError("duplicate splits up to complement")
            C=tuple(C)
        self.masks=C
        self.pairs=tuple(combinations(range(n),2))
        self.paths=tuple(tuple(s for s,m in enumerate(C) if ((m>>i)^(m>>j))&1)
                         for i,j in self.pairs)
        self.graph=tuple(frozenset(j for j,b in enumerate(C) if i!=j and
            ((a&b)==0 or (a&b)==a or (a&b)==b)) for i,a in enumerate(C))

    def __len__(self):
        return len(self.masks)

    def sides(self):
        return tuple(tuple(j for j in range(self.n) if (m>>j)&1) for m in self.masks)

    def supports(self):
        """All nonempty compatible supports exactly once, not just maximal cliques."""
        def rec(K,J):
            for it,j in enumerate(J):
                P=K+(j,)
                yield P
                yield from rec(P,tuple(u for u in J[it+1:] if u in self.graph[j]))
        return rec((),tuple(range(len(self))))

    def check_lift(self,Q):
        A=symmetric(Q,len(self),True)
        if any(A[i][j] and j not in self.graph[i]
               for i,j in combinations(range(len(self)),2)):
            raise ValueError("nonzero entry at an incompatible split pair")
        return A

    def project(self,Q):
        """Map a nonnegative sparse rational lift to an observed squared table.

        Validation here does NOT require CP or PSD. Use the correct certificate.
        """
        A=self.check_lift(Q)
        D=[[F(0)]*self.n for _ in range(self.n)]
        for (i,j),P in zip(self.pairs,self.paths):
            D[i][j]=D[j][i]=sum((A[a][b] for a in P for b in P),F(0))
        return tuple(tuple(row) for row in D)

    def factor_gram(self,factors):
        Q=[[F(0)]*len(self) for _ in self.masks]
        for w,vector in factors:
            w=F(w); a=tuple(map(F,vector))
            if w<0 or len(a)!=len(self) or any(v<0 for v in a):
                raise ValueError("bad tree factor")
            J=tuple(i for i,v in enumerate(a) if v)
            if any(j not in self.graph[i] for i,j in combinations(J,2)):
                raise ValueError("factor uses incompatible splits")
            for i in J:
                for j in J:
                    Q[i][j]+=w*a[i]*a[j]
        return tuple(tuple(row) for row in Q)

    def from_factors(self,factors):
        return self.project(self.factor_gram(factors))

    def rooted_tree(self,vector):
        """One-factor realization; vertex 0 is root, factor code 1+s is split s.

        Output (edges, mark_vertices), with edge lengths before global scaling.
        """
        a=tuple(map(F,vector))
        if len(a)!=len(self) or any(v<0 for v in a):
            raise ValueError("bad edge length vector")
        I=tuple(i for i,v in enumerate(a) if v)
        if any(j not in self.graph[i] for i,j in combinations(I,2)):
            raise ValueError("factor uses incompatible splits")
        C=self.masks
        def minimal(J):
            return 0 if not J else 1+min(J,key=lambda j:C[j].bit_count())
        edges=tuple((1+i,minimal([j for j in I if i!=j and C[i]&C[j]==C[i]]),a[i])
                    for i in I)
        marks=tuple(minimal([j for j in I if C[j]&(1<<v)]) for v in range(self.n))
        return edges,marks

    def pullback(self,stress):
        """stress is a symmetric observed n x n matrix; only i<j summed."""
        S=symmetric(stress,self.n)
        H=[[F(0)]*len(self) for _ in self.masks]
        for (i,j),P in zip(self.pairs,self.paths):
            for a in P:
                for b in P:
                    H[a][b]+=S[i][j]
        return tuple(tuple(row) for row in H)

    def dual_min(self,stress):
        """Exact minimum over all single-tree factors of split-length sum 1.

        Returns exact rational minimum and a compatible witness on the menu.
        May be exponential in the number of compatible supports.
        """
        if not len(self):
            return {"min":None,"support":(),"factor":(),"supports":0,"solved":0}
        H=self.pullback(stress); best=None; solved=count=0
        for I in self.supports():
            k=len(I); count+=1
            K=[[H[i][j] for j in I]+[-1] for i in I]+[[1]*k+[0]]
            q=_solve(K,[0]*k+[1])
            if q is None or any(v<=0 for v in q[:-1]):
                continue
            solved+=1
            if best is None or q[-1]<best[0]:
                best=(q[-1],I,q[:-1])
        value,I,x=best
        J=dict(zip(I,x))
        return {"min":value,"support":I,"factor":tuple(J.get(j,F(0))
                for j in range(len(self))),"supports":count,"solved":solved}

    def box_upper(self,stress,L,U):
        S=symmetric(stress,self.n)
        L=symmetric(L,self.n,True); U=symmetric(U,self.n,True)
        if any(L[i][j]>U[i][j] for i,j in self.pairs):
            raise ValueError("reversed bounds")
        return sum((S[i][j]*(U if S[i][j]>0 else L)[i][j] for i,j in self.pairs),F(0))

    def triangle_free_factorization(self,Q):
        """Exact given rational lift on its positive support graph, not on D.

        If support is triangle-free, comparison PSD iff CP, with a rational
        weighted decomposition. If triangles exist this routine declines.
        """
        A=self.check_lift(Q); m=len(A)
        G=[{j for j in range(m) if j!=i and A[i][j]>0} for i in range(m)]
        if any(G[i]&G[j] for i,j in combinations(range(m),2) if j in G[i]):
            return {"status":"unknown","reason":"positive support has a triangle"}
        M=tuple(tuple(A[i][j] if i==j else -A[i][j] for j in range(m)) for i in range(m))
        if not psd(M):
            return {"status":"no","reason":"comparison matrix is not PSD"}
        V=[F(0)]*m; todo=set(range(m))
        while todo:
            a=min(todo); todo.remove(a); I=[a]
            for i in I:
                J=sorted(G[i]&todo); todo.difference_update(J); I.extend(J)
            k=len(I)
            K=[[M[i][j] for j in I]+[-1] for i in I]+[[1]*k+[0]]
            z=_solve(K,[0]*k+[1])
            if z is None or any(w<=0 for w in z[:-1]) or z[-1]<0:
                raise ArithmeticError("comparison decomposition check failed")
            for i,w in zip(I,z): V[i]=w
        out=[]; extra=[A[i][i] for i in range(m)]
        for i,j in combinations(range(m),2):
            if not A[i][j]: continue
            a=A[i][j]*V[j]/V[i]; b=V[i]/V[j]
            x=[F(0)]*m; x[i]=F(1); x[j]=b
            extra[i]-=a; extra[j]-=a*b*b
            out.append((a,tuple(x)))
        for i,e in enumerate(extra):
            if e<0: raise ArithmeticError("negative residual")
            if e:
                out.append((e,tuple(F(i==j) for j in range(m))))
        return {"status":"yes","factors":tuple(out),"scaling":tuple(V)}



def graph_split_menu(vertices,edges):
    """Realize an arbitrary graph as compatibility, with injective projection.

    Returns (menu, private_label_by_split, shared_label_by_NONedge).
    The root label is 0. At most 1+vertices+binom(vertices,2) labels.
    """
    if type(vertices) is not int or vertices<1:
        raise ValueError("at least one vertex")
    E=set()
    for i,j in edges:
        if not all(type(a) is int and 0<=a<vertices for a in (i,j)) or i==j:
            raise ValueError("edge must join distinct vertices")
        E.add((min(i,j),max(i,j)))
    labels=tuple(range(1,vertices+1))
    S=[{i} for i in labels]; missing={}
    for a,b in combinations(range(vertices),2):
        if (a,b) in E: continue
        v=1+vertices+len(missing)
        missing[a,b]=v
        S[a].add(v); S[b].add(v)
    return Menu(1+vertices+len(missing),S),labels,missing


def private_recover(D, private, root=0):
    """Unique lift when each listed label lies in exactly one menu side.

    Caller must independently verify the private-label hypothesis and any
    non-private distances by reprojection when needed.
    """
    A=symmetric(D,nonnegative=True); P=tuple(private)
    if len(set((root,)+P))!=1+len(P) or any(
            type(i) is not int or not 0<=i<len(A) for i in ((root,)+P)):
        raise ValueError("invalid private labels")
    return tuple(tuple((A[i][j]-A[root][i]-A[root][j])/2 if i!=j else A[root][i]
                       for j in P) for i in P)
