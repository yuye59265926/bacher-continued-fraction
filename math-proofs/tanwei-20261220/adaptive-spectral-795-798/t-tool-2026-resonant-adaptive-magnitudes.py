"""A320: unit real vectors from n adaptive magnitude reads (Python 3.10+).
Decimal reference implementation; proofs in #797, not interval-certified code.
For A=a I+xx^T, rank-one spectral reads reduce to magnitude x·w without roots.
The finite grid of the directional separator is a fallback, not a speed claim.
"""
from decimal import Decimal as D, localcontext
from itertools import combinations, product


def dot(x,y):
    return sum((a*b for a,b in zip(x,y)),D(0))


def norm(x):
    return dot(x,x).sqrt()


def unit(x):
    r=norm(x)
    if not r:
        raise ValueError("zero vector")
    return tuple(a/r for a in x)


def sub(x,y):
    return tuple(a-b for a,b in zip(x,y))


def phase_distance(x,y):
    return min(norm(sub(x,y)),norm(tuple(a+b for a,b in zip(x,y))))


def basis(n,i):
    return tuple(D(int(j==i)) for j in range(n))


def margin(m,K):
    if m==1:
        return D(1)
    return D(1)/(4*m*max(K,1))


def choose_direction(vectors,m):
    """Normalize nonzero differences and separate by one unit linear form."""
    U=tuple(unit(x) for x in vectors if any(x))
    if not U or m==1:
        return basis(m,0)
    K=len(U)
    mu=margin(m,K)
    # Cheap candidates; acceptance still checks the same finite-menu margin.
    quick=([basis(m,i) for i in range(m)] +
           [tuple(D(s) for s in b) for b in product((-1,1),repeat=m)])
    for q in quick:
        c=unit(q)
        if min(abs(dot(c,u)) for u in U)>=mu:
            return c
    for q in product(range(-K,K+1),repeat=m):
        if not any(q):
            continue
        c=unit(tuple(map(D,q)))
        if min(abs(dot(c,u)) for u in U)>=mu:
            return c
    raise ArithmeticError("finite menu exhausted; increase precision")


def triangular_norm(m):
    return 2**m-1


def thresholds(n):
    if n<2:
        raise ValueError("n must be at least two")
    t=[D(0)]*(n-1)
    t[-1]=D(1)/(8*triangular_norm(n-1))
    for m in range(n-2,0,-1):
        q=2**m
        t[m-1]=t[m]*margin(m,q*(q-1)//2)/(8*triangular_norm(m))
    return tuple(t)


def centres(rows,data):
    """Solve all signed triangular systems, exact ties removed."""
    out=set()
    for signs in product((-1,1),repeat=len(data)):
        h=[]
        for c,s,m in zip(rows,signs,data):
            h.append(s*m-dot(c,h))
        out.add(tuple(h))
    return tuple(sorted(out))


def final_signed_choice(X,read,n):
    """Candidates must be unit vectors; requires one last magnitude oracle."""
    diffs=[]
    for a,b in combinations(X,2):
        diffs.append(sub(a,b))
        diffs.append(tuple(p+q for p,q in zip(a,b)))
    w=choose_direction(diffs,n)
    m=read(w)
    return min(X,key=lambda x:abs(abs(dot(w,x))-m))


def recover(n,oracle,precision=80):
    """oracle(w) returns noisy magnitude for the requested unit Decimal vector.
    Returns (unit representative, number of reads, first anchor index or None).
    Noise bound not required by the routine. Accuracy needs suitable precision.
    """
    with localcontext() as ctx:
        ctx.prec=precision
        T=thresholds(n)
        rows=[]
        data=[]
        count=0
        def read(w):
            nonlocal count
            count+=1
            return max(D(0),D(oracle(tuple(w))))
        for j in range(n-1):
            H=centres(rows,data)
            c=choose_direction((sub(a,b) for a,b in combinations(H,2)),j) if j else ()
            L=c+(D(1),)+(D(0),)*(n-j-1)
            Ln=norm(L)
            b=Ln*read(tuple(t/Ln for t in L))
            if b>=T[j]:
                eta=T[j]/4
                later=[]
                for i in range(j+1,n):
                    V=L[:i]+(eta,)+L[i+1:]
                    vn=norm(V)
                    later.append((vn*read(tuple(t/vn for t in V))-b)/eta)
                target=1-dot(later,later)
                h=min(H,key=lambda h:abs(dot(h,h)+(b-dot(c,h))**2-target))
                x=h+(b-dot(c,h),)+tuple(later)
                return unit(x),count,j
            rows.append(c)
            data.append(b)
        X=[]
        for h in centres(rows,data):
            X.append(h+((1-dot(h,h)).sqrt(),))
        return final_signed_choice(X,read,n),count,None


def recover_fixed3(oracle,precision=80):
    """n=3, fixed first directions e0 and (e0+e1)/sqrt(2), adaptive last.
    Uses the same two-branch energy test when either first read is large.
    """
    with localcontext() as ctx:
        ctx.prec=precision
        zero=D(0)
        c=D(1)/D(2).sqrt()
        u=(D(1),zero,zero)
        v=(c,c,zero)
        e=(zero,zero,D(1))
        def read(w):
            return max(D(0),D(oracle(tuple(w))))
        a,b=read(u),read(v)
        if max(a,b)<D(1)/16:
            X=[]
            for sa,sb in product((-1,1),repeat=2):
                h=(a*sa,b*sb/c-a*sa)
                X.append(h+((1-dot(h,h)).sqrt(),))
            return final_signed_choice(tuple(sorted(set(X))),read,3)
        if a<b:
            a,b=b,a
            u,v=v,u
        eta=D(1)/64
        l=tuple(q+eta*d for q,d in zip(u,e))
        z=(norm(l)*read(unit(l))-a)/eta
        choices=((D(s)*b-c*a)/c for s in (-1,1))
        y=min(choices,key=lambda y:abs(a*a+y*y+z*z-1))
        second=tuple((q-c*p)/c for p,q in zip(u,v))
        return unit(tuple(a*p+y*q+z*r for p,q,r in zip(u,second,e)))


def spectrum_rank_one_resonant(x,w,a=0):
    """Full ordered true spectrum for A=aI+xx.T, ||x||=||w||=1."""
    m=abs(dot(x,w))
    a=D(a)
    return (a,)*(len(x)-2)+(a+1-m,a+1+m)


def fixed_prefix_pair(h,e,z,w,eps):
    """Witness for a fixed full-rank prefix in the lower-bound geometry.
    h,e,z are orthonormal: z perpendicular to prefix, e dual to one row,
    and h perpendicular to that row. Caller certifies those conditions.
    w is the unit last probe chosen from the common prefix. eps in (0,1/16).
    Returns (x,y, branch); the common last record uses the midpoint magnitude.
    """
    eps=D(eps)
    t=(eps.sqrt()**3).sqrt()
    lam=eps.sqrt()/2
    a=dot(z,w)
    if a<0:
        z=tuple(-v for v in z)
        a=-a
    p=tuple((1-t*t).sqrt()*v+t*q for v,q in zip(h,e))
    q=tuple((1-t*t).sqrt()*v-t*b for v,b in zip(h,e))
    def lift(x,s):
        return tuple((1-s*s).sqrt()*v+s*b for v,b in zip(x,z))
    if a<6*eps.sqrt().sqrt():
        return lift(p,t/8),lift(p,-t/8),"one branch"
    target=dot(p,w)
    lo,hi=-lam,lam
    assert dot(lift(q,lo),w)<=target<=dot(lift(q,hi),w)
    for _ in range(4*int(-eps.log10()+30)):
        mid=(lo+hi)/2
        if dot(lift(q,mid),w)<target:
            lo=mid
        else:
            hi=mid
    return p,lift(q,(lo+hi)/2),"two branches"
