"""A361: exact limit vertices of a small boxed Laurent-linear graph.
Input observables: list of rows of Laurent polynomials {integer: rational}.
With 0<=x<=1 and -1<=A(t)x<=1, t->0+, return all limiting active-basis
vertices (x,A(t)x), with exact coordinates. Their convex hull is the limit.
Exponential basis enumeration; intentionally capped for small explicit check cases.
Also provides the exact-formula four-cycle profile via stable Decimal evaluation.
"""
from fractions import Fraction as F
from itertools import combinations,permutations
from decimal import Decimal,localcontext

def poly(a):
    if isinstance(a,dict):
        return {int(k):F(v) for k,v in a.items() if v}
    return {0:F(a)} if a else {}

def add(a,b,scale=1):
    if not scale:
        return a.copy()
    r=a.copy()
    for k,v in b.items():
        r[k]=r.get(k,0)+scale*v
        if not r[k]:
            del r[k]
    return r

def mul(a,b):
    r={}
    for i,v in a.items():
        for j,w in b.items():
            k=i+j
            r[k]=r.get(k,0)+v*w
    return {k:v for k,v in r.items() if v}

def leading(a):
    if not a:
        return (None,F(0))
    d=min(a)
    return d,a[d]

def ratio_at_zero(a,b):
    if not a:
        return F(0)
    i,x=leading(a);j,y=leading(b)
    if i<j:
        raise ArithmeticError("verified bounded vertex cannot diverge")
    return x/y if i==j else F(0)

def limit_vertices(m,observables,max_bases=25000):
    """Rows may repeat/vanish. Return {vertex_tuple: one active-index tuple}.
    Interior/duplicate limit points can occur; the convex hull is exact.
    """
    from math import comb
    if not isinstance(m,int) or m<1:
        raise ValueError("positive dimension required")
    A=tuple(tuple(poly(c) for c in r) for r in observables)
    if any(len(r)!=m for r in A):
        raise ValueError("wrong row size")
    Z=poly(0);O=poly(1)
    C=[]
    for i in range(m):
        row=tuple(O if i==j else Z for j in range(m))
        C.append((row,O));C.append((tuple(add(Z,a,-1) for a in row),Z))
    for row in A:
        C.append((row,O)); C.append((tuple(add(Z,a,-1) for a in row),O))
    if comb(len(C),m)>max_bases:
        raise ValueError("basis budget exceeded")
    perms=[]
    for p in permutations(range(m)):
        s=(-1)**sum(p[i]>p[j] for i in range(m) for j in range(i+1,m))
        perms.append((p,s))
    def det(mat):
        out={}
        for p,s in perms:
            v=O
            for i,j in enumerate(p):
                v=mul(v,mat[i][j])
                if not v:
                    break
            out=add(out,v,s)
        return out
    def dotpoly(a,b):
        out={}
        for z,w in zip(a,b):
            out=add(out,mul(z,w))
        return out
    out={}
    for ids in combinations(range(len(C)),m):
        rows,rhs=zip(*(C[j] for j in ids))
        den=det(rows)
        if not den:
            continue
        sg=1 if leading(den)[1]>0 else -1
        num=tuple(det(tuple(tuple(rhs[i] if j==v else rows[i][j] for j in range(m))
                            for i in range(m))) for v in range(m))
        if any(sg*leading(add(mul(b,den),dotpoly(a,num),-1))[1]<0 for a,b in C):
            continue
        img=tuple(dotpoly(a,num) for a in A)
        vertex=tuple(ratio_at_zero(r,den) for r in num+img)
        out.setdefault(vertex,ids)
    return out

def cycle_profile(digits=70):
    """A360 square_example() (without extra vertex), strict endpoint X1=0."""
    with localcontext() as ctx:
        ctx.prec=digits
        x=Decimal(9)/8
        y=3*Decimal(10).sqrt()/8
        z=y.sqrt()/2
        C=(24*x*y*y*z).ln()-4
        return x,y,z,C

if __name__=="__main__":
    # Keep the hidden first-order offset, even though leading x0=x1.
    hull=limit_vertices(2,[[{-1:1},{-1:-1}]])
    print("Laurent graph limit candidate vertices:",sorted(hull))
    print("cycle profile",cycle_profile())
