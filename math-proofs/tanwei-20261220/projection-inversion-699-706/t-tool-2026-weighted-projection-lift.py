"""A223: exact weighted projection-to-transport certificate (stdlib Fraction).

Input finite probability lists of (coordinate_tuple, weight) and scalar
linear projections. Returns a feasible original-space coupling, or an
explicit corrected pair witnessing failure of exact injectivity. It is
not a global search for injectivity or for a minimum transport cost.
"""
from fractions import Fraction as Q


def dot(u,v):
    return sum((a*b for a,b in zip(u,v)),Q(0))


def rref(A,k):
    M=[list(map(Q,row)) for row in A]
    piv=[];s=0
    for j in range(k):
        h=next((h for h in range(s,len(M)) if M[h][j]),None)
        if h is None:
            continue
        M[s],M[h]=M[h],M[s]
        a=M[s][j]; M[s]=[z/a for z in M[s]]
        for i in range(len(M)):
            if i!=s and M[i][j]:
                a=M[i][j]
                M[i]=[x-a*y for x,y in zip(M[i],M[s])]
        piv.append(j);s+=1
        if s==len(M):
            break
    return M,piv


def coupling_constraints(m,k,l):
    cols=m*k*l
    rows=[]
    for j in range(1,m):
        for i in range(k):
            R=[0]*cols
            for b in range(l):
                R[i*l+b]=1; R[j*k*l+i*l+b]=-1
            rows.append(R)
        for b in range(l):
            R=[0]*cols
            for i in range(k):
                R[i*l+b]=1; R[j*k*l+i*l+b]=-1
            rows.append(R)
    rows.append([int(i<k*l) for i in range(cols)])
    return rows


def kernel_step(A,Z):
    active=[i for i,z in enumerate(Z) if z]
    M,piv=rref([[row[i] for i in active] for row in A],len(active))
    free=next((i for i in range(len(active)) if i not in piv),None)
    if free is None:
        return None
    h=[Q(0)]*len(Z)
    h[active[free]]=Q(1)
    for i,j in enumerate(piv):
        h[active[j]]=-M[i][free]
    return h


def decompose(G,m,k,l):
    C=coupling_constraints(m,k,l)
    residue=list(map(Q,G))
    while any(residue):
        M=sum(residue[:k*l])
        v=[x/M for x in residue]
        while True:
            h=kernel_step(C,v)
            if h is None:
                break
            b=min(x/(-y) for x,y in zip(v,h) if y<0)
            v=[x+b*y for x,y in zip(v,h)]
        a=min(x/y for x,y in zip(residue,v) if y)
        residue=[x-a*y for x,y in zip(residue,v)]
        yield a,tuple(v)


def sorted_coupling(P,R,ell):
    k,l=len(P),len(R)
    I=sorted(range(k),key=lambda i:dot(ell,P[i][0]))
    J=sorted(range(l),key=lambda j:dot(ell,R[j][0]))
    remP=[w for x,w in P];remR=[w for x,w in R]
    g=[Q(0)]*(k*l)
    a=b=0
    while a<k and b<l:
        i,j=I[a],J[b]
        w=min(remP[i],remR[j]);g[i*l+j]+=w
        remP[i]-=w;remR[j]-=w
        if not remP[i]:
            a+=1
        if not remR[j]:
            b+=1
    return g


def coupling_from_projections(P,R,ells):
    k,l=len(P),len(R);m=len(ells)
    if not k or not l:
        raise ValueError('nonempty lists required')
    D=len(P[0][0])
    if not m or any(len(v)!=D for v in ells):
        raise ValueError("inconsistent projections")
    P=[(tuple(map(Q,z)),Q(w)) for z,w in P]
    R=[(tuple(map(Q,z)),Q(w)) for z,w in R]
    ells=[tuple(map(Q,v)) for v in ells]
    if any(w<0 or len(z)!=D for z,w in P+R) or any(sum(w for z,w in L)!=1 for L in (P,R)):
        raise ValueError("require probability measures in the same finite dimension")
    G=sum((sorted_coupling(P,R,e) for e in ells),[])
    Z=sum((list(z) for z,w in P+R),[])
    out=[Q(0)]*(k*l); count=0
    for alpha,v in decompose(G,m,k,l):
        count+=1
        rows=[]
        for z,ell in enumerate(ells):
            for i in range(k):
                for j in range(l):
                    if not v[z*k*l+i*l+j]:
                        continue
                    row=[Q(0)]*((k+l)*D)
                    row[i*D:(i+1)*D]=ell
                    row[(k+j)*D:(k+j+1)*D]=[-e for e in ell]
                    rows.append(row+[-dot(row,Z)])
        M,J=rref(rows,len(Z))
        V=list(Z)
        for h,j in enumerate(J):
            V[j]+=M[h][-1]
        X=[tuple(V[i*D:(i+1)*D]) for i in range(k+l)]
        A=[sum(v[i*l:i*l+l]) for i in range(k)]
        B=[sum(v[i*l+j] for i in range(k)) for j in range(l)]
        AX=tuple((X[i],A[i]) for i in range(k) if A[i])
        BX=tuple((X[k+j],B[j]) for j in range(l) if B[j])
        for i in range(k):
            for j in range(l):
                if X[i]==X[k+j]:
                    mass=min(A[i],B[j]);out[i*l+j]+=alpha*mass
                    A[i]-=mass;B[j]-=mass
        if any(A) or any(B):
            return {"counterexample":(AX,BX),"pieces":count}
    return {"coupling":tuple(out),"direction_couplings":tuple(G),"pieces":count}


def cancel_common(G,k,l,i,j,mass):
    """Remove the same mass from two labels at an identical actual point.

    Caller certifies geometric co-location. Returned feasible coupling
    obeys the usual relay-via-that-point p-cost bound.
    """
    G=list(map(Q,G)); mass=Q(mass)
    if len(G)!=k*l or not (0<=i<k and 0<=j<l) or min(G)<0:
        raise ValueError("bad coupling")
    if not (0<=mass<=min(sum(G[i*l:(i+1)*l]),sum(G[h*l+j] for h in range(k)))):
        raise ValueError("bad common mass")
    h=i*l+j
    d=min(G[h],mass)
    G[h]-=d
    rem=mass-d
    while rem:
        a=next(a for a in range(k) if a!=i and G[a*l+j])
        b=next(b for b in range(l) if b!=j and G[i*l+b])
        z=min(rem,G[a*l+j],G[i*l+b])
        G[a*l+j]-=z
        G[i*l+b]-=z
        G[a*l+b]+=z
        rem-=z
    return tuple(G)


if __name__=="__main__":
    P=[((0,0),Q(1,3)),((1,2),Q(2,3))]
    R=[((0,0),Q(2,3)),((1,2),Q(1,3))]
    print(coupling_from_projections(P,R,[(1,0),(0,1),(-1,1)]))
