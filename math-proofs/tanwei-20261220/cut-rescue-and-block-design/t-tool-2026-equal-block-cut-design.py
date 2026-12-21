"""A280. Macro-count ambient E design for equal cactus cycles / equal theta paths.

Fixed-size blocks of edges. Cactus: all block counts even. Theta: counts
all have one common parity, which may vary between measurements. Optional
other edges are genuine bridges. Cuts are unnormalized and same-noise.
"""
from fractions import Fraction as F
from math import lcm
from itertools import product


def macro_types(h,L,t,mode):
    """Generate only min/max within-block second-count types per (r,J,parity)."""
    if h<2 or t<0 or mode not in ('cactus','theta') or L<(3 if mode=='cactus' else 2):
        raise ValueError("invalid block model")
    m=h*L+t
    for r in sorted({m//2,(m+1)//2}):
        for p in ((0,) if mode=='cactus' else (0,1)):
            cap=(L-p)//2
            for J in range(max(h*p,r-t),min(h*(p+2*cap),r)+1):
                if (J-h*p)%2:
                    continue
                U=(J-h*p)//2
                a,b=divmod(U,h)
                lo=(p+2*a,)*(h-b)+(p+2*a+2,)*b
                yield (r,lo)
                if cap:
                    u,v=divmod(U,cap)
                    hi=(p+2*cap,)*u+(p+2*v,)*int(v>0)+(p,)*(h-u-int(v>0))
                    hi=tuple(sorted(hi))
                    if hi!=lo:
                        yield (r,hi)


def macro_vector(h,L,t,r,counts):
    """Moment residual without denominators, target zero."""
    m=h*L+t
    J=sum(counts)
    Q=sum(q*(q-1) for q in counts)
    f=m*J-h*L*r
    p=r*(r-1)
    d=m*(m-1)
    return f,r*f,d*J*(J-1)-h*L*(h*L-1)*p,d*Q-h*L*(L-1)*p


def verify(h,L,t,mode,law):
    """Verify any valid macro law, not necessarily supported on extremes."""
    if h<2 or t<0 or mode not in ('cactus','theta') or L<(3 if mode=='cactus' else 2):
        raise ValueError("invalid block model")
    m=h*L+t
    z=[F(0)]*5
    for r,C,p in law:
        p=F(p)
        if p<0 or r not in (m//2,(m+1)//2) or len(C)!=h or any(
            not isinstance(x,int) or not 0<=x<=L for x in C
        ) or not 0<=r-sum(C)<=t:
            return False
        ps={x%2 for x in C}
        if (mode=='cactus' and ps!={0}) or len(ps)!=1:
            return False
        for j,a in enumerate((1,)+macro_vector(h,L,t,r,C)):
            z[j]+=a*p
    return z==[1,0,0,0,0]


def _basis_solve(cols,basis,rhs):
    """Tiny rational elimination. Return B^-1 rhs and B^-1 as rows."""
    d=len(rhs)
    X=[[F(cols[j][i]) for j in basis]+[F(i==j) for j in range(d)]+[F(rhs[i])]
       for i in range(d)]
    for i in range(d):
        k=next(j for j in range(i,d) if X[j][i])
        X[i],X[k]=X[k],X[i]
        p=X[i][i]
        X[i]=[x/p for x in X[i]]
        for j in range(d):
            if j!=i and X[j][i]:
                p=X[j][i]
                X[j]=[x-p*y for x,y in zip(X[j],X[i])]
    return [row[-1] for row in X],[row[d:2*d] for row in X]


def _dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def solve(h,L,t,mode,max_pivots=10000,only_r=None,certificate=False):
    """Exact Phase-I feasibility with Bland's tie rules. None is exact no.

    Raises RuntimeError, not a negative result, if a pivot cap is reached.
    certificate=True returns (law,None) or (None,exact separating vector).
    """
    S=tuple(z for z in macro_types(h,L,t,mode) if only_r is None or z[0]==only_r)
    d=5
    rhs=(1,0,0,0,0)
    k=len(S)
    cols=[(1,)+macro_vector(h,L,t,r,C) for r,C in S]
    cols.extend(tuple(int(i==j) for i in range(d)) for j in range(d))
    cost=[0]*k+[1]*d
    basis=list(range(k,k+d))
    for step in range(max_pivots+1):
        x,inv=_basis_solve(cols,basis,rhs)
        assert min(x)>=0
        value=_dot(x,[cost[j] for j in basis])
        if value==0:
            res=tuple((*S[j],w) for j,w in zip(basis,x) if w and j<k)
            assert verify(h,L,t,mode,res)
            return (res,None) if certificate else res
        dual=tuple(sum(cost[j]*r[i] for j,r in zip(basis,inv)) for i in range(d))
        enter=next((j for j,v in enumerate(cols) if cost[j]<_dot(dual,v)),None)
        if enter is None:
            assert dual[0]==value and verify_no(h,L,t,mode,dual,only_r)
            return (None,dual) if certificate else None
        y=[_dot(row,cols[enter]) for row in inv]
        leave=min((x[i]/d,basis[i],i) for i,d in enumerate(y) if d>0)[2]
        basis[leave]=enter
    raise RuntimeError("pivot limit; not classified")


def verify_no(h,L,t,mode,dual,only_r=None):
    """Check a strict rational separating certificate on all macro columns."""
    q=tuple(map(F,dual))
    return (len(q)==5 and q[0]>0 and
            all(_dot(q,(1,)+macro_vector(h,L,t,r,C))<=0
                for r,C in macro_types(h,L,t,mode) if only_r is None or r==only_r))


def bridge_free(h,L,mode):
    """Closed classification, no bridges, for the two equal-block modes."""
    if h<2 or mode not in ('cactus','theta') or L<(3 if mode=='cactus' else 2):
        raise ValueError("invalid block model")
    if L==2:
        return h%2==0
    if L==3:
        return h%4==1
    if L%2:
        return h%4!=2
    if mode=='theta' or L%4==0:
        return True
    return h%2==0 and L*L*(h-1)>=4*(h*L-1)


def sample_edges(h,L,t,mode,law,rng):
    """Outcomes use h consecutive blocks of L edges then t bridge indices."""
    law=tuple((r,C,F(p)) for r,C,p in law)
    if not verify(h,L,t,mode,law):
        raise ValueError("not an ambient-optimal law")
    z=lcm(*(p.denominator for r,C,p in law))
    x=rng.randrange(z)
    for r,C,p in law:
        a=int(p*z)
        if x<a:
            C=list(C)
            rng.shuffle(C)
            return tuple(i*L+j for i,q in enumerate(C) for j in rng.sample(range(L),q))+tuple(
                h*L+j for j in rng.sample(range(t),r-sum(C)))
        x-=a
    raise AssertionError("unreachable")
