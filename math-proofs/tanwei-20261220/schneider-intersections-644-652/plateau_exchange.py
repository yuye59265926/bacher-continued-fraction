"""A172: exact affine-right-access / exchange certificate.

Input an independent colored normal basis: radial slots use their actual
inner gradient, ordinary slots their inner affine-normal representative.
For each radial slot supply exact row generators of its true inner
affine-normal space. The marked ordinary slot is a plateau endpoint.
This verifies finite linear algebra only, not the analytic flat spaces.
Dependency: A161 exact rank.
"""
from collections import deque
from fractions import Fraction as Q
from analytic_seam_contact import rank


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def inverse(B):
    d=len(B)
    M=[list(map(Q,row))+[Q(j==i) for j in range(d)] for i,row in enumerate(B)]
    for j in range(d):
        i=next((i for i in range(j,d) if M[i][j]),None)
        if i is None:
            raise ValueError("not an independent basis")
        M[i],M[j]=M[j],M[i]
        p=M[j][j]
        M[j]=[a/p for a in M[j]]
        for k in range(d):
            if k!=j:
                p=M[k][j]
                if p:
                    M[k]=[a-p*b for a,b in zip(M[k],M[j])]
    return [r[d:] for r in M]


def plateau_exchange(basis, radial, marked, marked_gradient, inner_normals):
    """Returns direct drift, shortest exchange, or affine-constrained drift."""
    d=len(basis)
    R=set(radial)
    if d<1 or any(len(row)!=d for row in basis) or len(marked_gradient)!=d:
        raise ValueError("basis dimension")
    if marked in R or any(i<0 or i>=d for i in R|{marked}):
        raise ValueError("invalid radial/marked indices")
    if set(inner_normals)!=R or any(len(v)!=d for A in inner_normals.values() for v in A):
        raise ValueError("need normal generators for radial slots")
    B=[tuple(map(Q,row)) for row in basis]
    p=tuple(map(Q,marked_gradient))
    D=list(zip(*inverse(B))) # dual columns, B_i . D_j = 1[i=j]
    coeff=[dot(p,v) for v in D]
    O=set(range(d))-R
    hit=next((i for i in sorted(O) if coeff[i]),None)
    if hit is not None:
        v=tuple(z if coeff[hit]>0 else -z for z in D[hit])
        return {"kind":"direct_drift","direction":v}
    roots=[j for j in sorted(R) if coeff[j]]
    parent={j:None for j in roots}
    edge={}
    queue=deque(roots)
    graph={}
    for i in sorted(R):
        E={}
        for vec in inner_normals[i]:
            row=tuple(map(Q,vec))
            for j in sorted((R|{marked})-{i}):
                if j not in E and dot(row,D[j]):
                    E[j]=row
        graph[i]=E
    while queue and marked not in parent:
        i=queue.popleft()
        for j,v in sorted(graph[i].items()):
            if j not in parent:
                parent[j]=i
                edge[j]=v
                queue.append(j)
    if marked in parent:
        path=[marked]
        while parent[path[-1]] is not None:
            path.append(parent[path[-1]])
        path.reverse()
        new=list(B)
        new[marked]=p
        for i,j in zip(path,path[1:]):
            new[i]=edge[j]
        if rank(new,d)!=d:
            raise ArithmeticError("triangular exchange failed")
        return {"kind":"exchange","path":tuple(path),"basis":new,
                "radial":tuple(sorted((R-set(path[:-1]))|{marked}))}
    J=tuple(sorted(parent))
    W=[B[j] for j in J]+[tuple(map(Q,v)) for j in J for v in inner_normals[j]]
    v=D[marked]
    others=tuple(sorted(R-set(J)))
    if (any(dot(w,v) for w in W)
        or rank(W+[B[i] for i in others],d)!=rank(W,d)+len(others)
        or rank(W+[p],d)!=rank(W,d)):
        raise ArithmeticError("closed-block certificate failed")
    return {"kind":"affine_drift","frozen":J,"other_radial":others,
            "constraints":W,"direction":v}


def simultaneous_plateau_access(basis, radial, marked_gradients, inner_normals):
    """Sufficient closed-block test for several ordinary plateau slots.

    No negative conclusion follows when a required hypothesis fails.
    Each marked gradient must lie in the span of the radial basis rows.
    """
    d=len(basis)
    R=set(radial)
    H=set(marked_gradients)
    if (not H or R&H or any(i<0 or i>=d for i in H|R)
        or any(len(row)!=d for row in basis)
        or any(len(v)!=d for v in marked_gradients.values())
        or set(inner_normals)!=R
        or any(len(v)!=d for A in inner_normals.values() for v in A)):
        raise ValueError("incompatible basis or slots")
    B=[tuple(map(Q,row)) for row in basis]
    D=list(zip(*inverse(B)))
    roots=set()
    for i,p in marked_gradients.items():
        p=tuple(map(Q,p))
        c=[dot(p,v) for v in D]
        if any(c[j] for j in set(range(d))-R):
            raise ValueError("a marked gradient lies outside the radial span")
        roots.update(j for j in R if c[j])
    J=set(roots)
    todo=deque(sorted(roots))
    while todo:
        j=todo.popleft()
        for w in inner_normals[j]:
            w=tuple(map(Q,w))
            if any(dot(w,D[h]) for h in H):
                return {"kind":"unresolved","reachable_slot":j}
            for i in sorted(R-J):
                if dot(w,D[i]):
                    J.add(i)
                    todo.append(i)
    W=[B[j] for j in sorted(J)]+[tuple(map(Q,w)) for j in sorted(J)
                                  for w in inner_normals[j]]
    outside=tuple(sorted(R-J))
    v=tuple(sum(D[h][i] for h in H) for i in range(d))
    if (any(dot(w,v) for w in W)
        or rank(W+[B[i] for i in outside],d)!=rank(W,d)+len(outside)):
        raise ArithmeticError("simultaneous block does not satisfy its rank identities")
    return {"kind":"affine_drift","frozen":tuple(sorted(J)),
            "other_radial":outside,"constraints":W,"direction":v}


if __name__=="__main__":
    B=[(1,0),(0,1)]
    assert plateau_exchange(B,[0],1,(1,0),{0:[(0,1)]})["kind"]=="exchange"
    print("A172 minimal example OK")

