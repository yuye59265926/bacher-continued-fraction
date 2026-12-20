"""Exact stationary-minorization LP data and certificates for fixed HMM factors.

Input fixed positive stationary masses pi; each state's emission distribution;
and each state's prescribed next-label probability vector. For the ordinary
reversible stationary HMMs with these factors and their canonical order-two
observation law, admissible stationary flows obey this finite linear system.

    python fixed_factor_minorization.py demo 1/10
    python fixed_factor_minorization.py json input.json

JSON keys pi, emissions, rays. Integers or rational strings. Output LP rows
over symmetric stationary-flow coordinates and a common alpha. The tool
supplies/audits exact primal and deterministic-block dual certificates; it
does not choose different factors or call an LP solver. Python stdlib only.
"""
from fractions import Fraction as Q
from itertools import product
from argparse import ArgumentParser
import json


def model(pi,emissions,rays):
    pi=tuple(map(Q,pi))
    E,R=(tuple(tuple(map(Q,r)) for r in M) for M in (emissions,rays))
    n=len(pi)
    if not n or len(E)!=n or len(R)!=n or not E[0]:
        raise ValueError("bad dimensions")
    m=len(E[0])
    if min(pi)<=0 or sum(pi)!=1:
        raise ValueError("pi must be positive and normalized")
    if any(len(row)!=m or min(row)<0 or sum(row)!=1 for row in E+R):
        raise ValueError("probability vectors must be nonnegative and normalized")
    p=tuple(tuple(sum(pi[x]*E[x][a]*R[x][b] for x in range(n))
                  for b in range(m)) for a in range(m))
    if any(sum(row)==0 for row in p):
        raise ValueError("drop labels that never emit")
    if any(p[a][b]!=p[b][a] for a,b in product(range(m),repeat=2)):
        raise ValueError("asymmetric pair marginals")
    D=tuple(tuple(tuple(sum(pi[x]*E[x][i]*R[x][a]*R[x][c] for x in range(n))
                        for c in range(m)) for a in range(m)) for i in range(m))
    return dict(pi=pi,emissions=E,rays=R,pairs=p,triples=D)


def lp_data(M):
    """list of affinely constrained symmetric flows and global floor rows."""
    pi,E,R,p,D=(M[k] for k in ("pi","emissions","rays","pairs","triples"))
    n,m=len(pi),len(p)
    eq=[]
    def addrow(x,row,b):
        eq.append((tuple((min(x,y),max(x,y),c) for y,c in enumerate(row) if c),b))
    for x in range(n):
        addrow(x,(1,)*n,pi[x])
        for i in range(m):
            addrow(x,[E[y][i] for y in range(n)],pi[x]*R[x][i])
            for a in range(m):
                if not E[x][a]:
                    continue
                for c in range(m):
                    b=pi[x]*R[x][i]*D[i][a][c]/p[a][i] if p[a][i] else Q(0)
                    addrow(x,[E[y][i]*R[y][c] for y in range(n)],b)
    floors=tuple((x,y,pi[x]*pi[y]) for x in range(n) for y in range(x,n))
    return dict(equalities=eq,floors=floors,alpha_interval=(0,1),
                description="F[x,y]-alpha*weight >= 0; maximize alpha")


def verify_flow(M,F,alpha=0):
    F=tuple(tuple(map(Q,row)) for row in F)
    alpha=Q(alpha)
    n=len(M["pi"])
    if len(F)!=n or any(len(row)!=n for row in F) or not 0<=alpha<=1:
        return False
    if any(F[i][j]!=F[j][i] for i in range(n) for j in range(i)):
        return False
    L=lp_data(M)
    return (all(F[i][j]>=alpha*w for i,j,w in L["floors"]) and
            all(sum(F[i][j]*c for i,j,c in row)==b for row,b in L["equalities"]))


def deterministic_labels(M):
    L=[next((j for j,a in enumerate(e) if a==1),None) for e in M["emissions"]]
    if None in L:
        raise ValueError("requires deterministic emissions")
    return tuple(L)


def canonical(M):
    a=deterministic_labels(M)
    p,pi,R=M["pairs"],M["pi"],M["rays"]
    return tuple(tuple(pi[x]*pi[y]*R[x][a[y]]*R[y][a[x]]/p[a[x]][a[y]]
                       if p[a[x]][a[y]] else Q(0) for y in range(len(pi)))
                 for x in range(len(pi)))


def nullspace(A):
    A=[list(map(Q,row)) for row in A]
    n=len(A[0])
    found=[]
    for j in range(n):
        d=len(found)
        k=next((i for i in range(d,len(A)) if A[i][j]),None)
        if k is None:
            continue
        A[k],A[d]=A[d],A[k]
        A[d]=[a/A[d][j] for a in A[d]]
        for i in range(len(A)):
            if i!=d and A[i][j]:
                p=A[i][j]
                A[i]=[a-p*b for a,b in zip(A[i],A[d])]
        found.append(j)
    out=[]
    for j in range(n):
        if j not in found:
            w=[Q(0)]*n
            w[j]=Q(1)
            for i,k in enumerate(found):
                w[k]=-A[i][j]
            out.append(tuple(w))
    return tuple(out)


def block_dual(M,a,b,Qab):
    """Nonnegative dual table Qab, tested against both block nullspaces.

    Indices in Qab are within (source label a, target label b), in state
    index order. On a diagonal block Qab is required symmetric. Returns an
    exact upper bound on the common uniform floor alpha.
    """
    labels=deterministic_labels(M)
    I=tuple(i for i,k in enumerate(labels) if k==a)
    J=tuple(i for i,k in enumerate(labels) if k==b)
    U=tuple(tuple(map(Q,row)) for row in Qab)
    if not I or not J or len(U)!=len(I) or any(len(row)!=len(J) or min(row)<0 for row in U):
        raise ValueError("invalid dual block")
    if a==b and any(U[i][j]!=U[j][i] for i in range(len(I)) for j in range(i)):
        raise ValueError("symmetrize the dual on a diagonal block")
    F=canonical(M)
    pi,R=M["pi"],M["rays"]
    l=nullspace(zip(*(R[i] for i in I)))
    r=nullspace(zip(*(R[j] for j in J)))
    if any(sum(U[i][j]*x*y for i,x in enumerate(z) for j,y in enumerate(t))
           for z in l for t in r):
        raise ValueError("dual is not orthogonal to residual matrices")
    w=sum(U[i][j]*pi[x]*pi[y] for i,x in enumerate(I) for j,y in enumerate(J))
    if not w:
        raise ValueError("zero dual")
    return sum(U[i][j]*F[x][y] for i,x in enumerate(I) for j,y in enumerate(J))/w


def family(epsilon):
    t=Q(epsilon)
    if not 0<t<=Q(1,6):
        raise ValueError("need 0 < epsilon <= 1/6")
    pi=(Q(1,6),Q(1,6),Q(1,6),Q(1,2))
    v=(t,Q(1,3),Q(2,3))
    R=tuple((x,1-x) for x in v)+((1-sum(v)/3,sum(v)/3),)
    E=((1,0),)*3+((0,1),)
    M=model(pi,E,R)
    F=canonical(M)
    z=(Q(1),3*t-2,1-3*t,Q(0))
    k=2*t*(1-3*t)/(3*(1-t*t))
    C=tuple(tuple(F[x][y]+pi[x]*pi[y]*k*z[x]*z[y] for y in range(4))
            for x in range(4))
    # In this three-state block, each stationary mass is the same,
    # so no per-entry rescaling of this dual table is needed.
    dual=((2-3*t,Q(1,2),0),(Q(1,2),0,0),(0,0,0))
    upper=block_dual(M,0,0,dual)
    if not verify_flow(M,C,upper):
        raise ArithmeticError("derived rational witness failed")
    return M,F,C,upper


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("demo","json"))
    p.add_argument("item")
    a=p.parse_args()
    try:
        if a.mode=="demo":
            M,F,C,alpha=family(a.item)
            n=len(M["pi"])
            amin=min(F[i][j]/(M["pi"][i]*M["pi"][j]) for i,j in product(range(n),repeat=2))
            out=dict(canonical_floor=amin,optimized_fixed_factor_floor=alpha,
                     canonical_flow=F,optimized_flow=C,model=M)
        else:
            with open(a.item,encoding="utf-8") as fd:
                D=json.load(fd,parse_float=str)
            out=lp_data(model(D["pi"],D["emissions"],D["rays"]))
        print(json.dumps(out,default=str))
    except (ValueError,KeyError,OSError) as error:
        p.error(str(error))


if __name__=="__main__":
    main()
