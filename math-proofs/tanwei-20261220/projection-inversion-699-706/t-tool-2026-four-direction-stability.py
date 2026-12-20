"""A222: exact four-direction tomography for at most four counting atoms.

Use normalized line slopes 0, infinity, 1, t, where finite t != 0,1.
Coordinates, direction parameters and all witness arithmetic are rational.
The bound treats equal counting atoms; no arbitrary-mass noise claim.
"""
from fractions import Fraction as Q
from itertools import permutations


def project(point,t):
    x,y=map(Q,point)
    return y,x,y-x,y-t*x


def signature(points,t):
    t=Q(t)
    rows=[project(z,t) for z in points]
    return tuple(tuple(sorted(row[j] for row in rows)) for j in range(4))


def eps_projection(P,R,t):
    A,B=signature(P,t),signature(R,t)
    if len(P)!=len(R):
        raise ValueError("requires equal counting masses")
    return max((abs(x-y) for a,b in zip(A,B) for x,y in zip(a,b)),default=Q(0))


def exact_collision_witness(t):
    t=Q(t)
    if t in (0,1):
        raise ValueError("four distinct slopes required")
    if t in (-1,Q(1,2),2):
        P=((0,0),(-2,-1),(-3,-4),(-1,-3))
        R=((-1,0),(0,-1),(-2,-4),(-3,-3))
        f=(lambda x,y:(y,x)) if t==Q(1,2) else ((lambda x,y:(x,x-y)) if t==-1 else (lambda x,y:(x,y)))
        return tuple(f(*z) for z in P),tuple(f(*z) for z in R)
    return (((0,0),(t,t-1),(2,t),(t+1,2*t),(1,2*t-1)),
            ((1,0),(0,t-1),(t,t),(2,2*t),(t+1,2*t-1)))


def latin_cases():
    for p in ((1,2,3,0),(1,0,3,2)):
        for s in permutations(range(4)):
            if any(s[i] in (i,p[i]) for i in range(4)):
                continue
            d=tuple(next(k for k in range(4) if k not in (i,p[i],s[i])) for i in range(4))
            if len(set(d))==4:
                yield p,s,d


def matrix(t,case):
    p,s,d=case; ip=[p.index(i) for i in range(4)]
    rows=[]
    for match,v in ((s,Q(1)),(d,Q(t))):
        for i in range(3):
            row=[Q(0)]*8
            row[i]-=v
            row[ip[match[i]]]+=v
            row[4+i]+=1
            row[4+match[i]]-=1
            rows.append(row[1:4]+row[5:])
    return rows


def eliminate(rows):
    M=[list(map(Q,row)) for row in rows]
    m=len(M);n=len(M[0]); r=0; det=Q(1)
    for j in range(n):
        k=next((k for k in range(r,m) if M[k][j]),None)
        if k is None:
            continue
        if k!=r:
            M[k],M[r]=M[r],M[k]
            det=-det
        v=M[r][j];det*=v
        M[r]=[z/v for z in M[r]]
        for i in range(m):
            if i!=r and M[i][j]:
                f=M[i][j]
                M[i]=[x-f*y for x,y in zip(M[i],M[r])]
        r+=1
        if r==m:
            break
    return r,det,M


def determinant(M):
    r,d,_=eliminate(M)
    return d if r==len(M) else Q(0)


def inverse_norm(M):
    n=len(M)
    G=[list(row)+[Q(i==j) for j in range(n)] for i,row in enumerate(M)]
    rank,_,R=eliminate(G)
    if any(R[i][j]!=int(i==j) for i in range(n) for j in range(n)):
        raise ValueError("singular")
    return max(sum(abs(z) for z in row[n:]) for row in R)


def stability_bound(t):
    t=Q(t)
    if t in (0,1,-1,Q(1,2),2):
        raise ValueError("direction tuple not stable in four-atom class")
    B=2*max(Q(1),abs(t))/min(Q(1),abs(t),abs(t-1))
    K=2+(1+abs(t))*B
    V=max(inverse_norm(matrix(t,c)) for c in latin_cases())
    return max(B*K**3,1+2*max(3,2+abs(t))*V)


if __name__=="__main__":
    t=Q(3)
    A,B=exact_collision_witness(t)
    print("five points per side; exact zero four-projection discrepancy:",eps_projection(A,B,t))
    print("certified four-counting-atom stability bound at t=3:",stability_bound(t))
