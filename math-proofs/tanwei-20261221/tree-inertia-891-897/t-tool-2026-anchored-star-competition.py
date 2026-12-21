"""A415: anchored CAT(0) star cuts, and exact narrow-band energy (#892).
Standard library only. All q are squared factors. No oracle for arbitrary
anchored subproblems is assumed.
"""
from fractions import Fraction as F
from collections import defaultdict

def star_jobs(arms,q):
    """Sorted strict-angle components and one shortest omitted anchor each.
    Returns tuple of (component indices, anchor index or None); Q<=q iff
    all these anchored subprofiles have sharp squared value at most q.
    """
    a=tuple(map(F,arms));q=F(q)
    if not a or min(a)<=0 or q<0: raise ValueError("invalid arms or q")
    I=sorted(range(len(a)),key=a.__getitem__)
    out=[]; block=[I[0]]
    for i,j in zip(I,I[1:]):
        x,y=a[i],a[j]
        if (x+y)**2<=q*(x*x+y*y):
            out.append(tuple(block));block=[]
        block.append(j)
    out.append(tuple(block))
    return tuple((b, (I[0] if b[0]!=I[0] else I[len(b)] if len(b)<len(I) else None))
                 for b in out)

def fold_check(caps_sq,keep,retract):
    """Verify C[r(i),r(j)]<=C[i,j] with image fixed in keep (full array).
    Such a mathematical fold lifts any allowed retained target by cloning.
    """
    C=tuple(tuple(map(F,row)) for row in caps_sq);n=len(C)
    keep=set(keep);r=tuple(retract)
    if not n or any(len(row)!=n for row in C):raise ValueError("square caps required")
    if any(C[i][i]!=0 or any(C[i][j]<0 or C[i][j]!=C[j][i] for j in range(n)) for i in range(n)):
        raise ValueError("a squared cap array must be symmetric, nonnegative, zero diagonal")
    if len(r)!=n or not keep.issubset(range(n)) or set(r)!=keep:return False
    if any(r[i]!=i for i in keep):return False
    return all(C[r[i]][r[j]]<=C[i][j] for i in range(n) for j in range(i))

def _law(points,probs):
    x=tuple(map(F,points));p=[F(1)]*len(x) if probs is None else list(map(F,probs))
    if not x or len(p)!=len(x) or min(p)<0 or not sum(p):
        raise ValueError("invalid law")
    result=defaultdict(F);Z=sum(p)
    for y,w in zip(x,p):
        if w:result[y]+=w/Z
    return sorted(result.items())

def _clip(lo,hi,A,B):
    """Inclusive interval clip for A+Bz>=0."""
    if B>0:lo=max(lo,-A/B)
    elif B<0:hi=min(hi,-A/B)
    elif A<0:return None
    return (lo,hi) if lo<=hi else None

def band_energy(points,mu,probs=None):
    """Exact E_short for a finite law at rational positions and mu>0.
    Returns (rational minimum, [(center_interval, support_candidates)] ...);
    interval endpoints equal for isolated minimizers. Support candidates may
    include zero-density boundary atoms. Inputs need not be sorted/distinct.
    """
    law=_law(points,probs);x,p=zip(*law)
    mu=F(mu)
    if mu<=0:raise ValueError("positive rescaled rate required")
    c=2/mu;n=len(x);best=None; rows=[]
    for i in range(n):
        P=P1=P2=F(0)
        for j in range(i,n):
            P+=p[j];P1+=p[j]*x[j];P2+=p[j]*x[j]**2
            m=P1/P;f=P2/P+2*c/P
            bounds=(x[0],x[-1])
            # Trial differences tau-(x_k-z)^2 are affine in z on this support.
            a=F(1);b=-2*m;t=f
            for k,(y,w) in enumerate(law):
                A=f-y*y; B=2*(y-m)
                if i<=k<=j:
                    a-=w*B*B/(4*c);b-=w*A*B/(2*c);t-=w*A*A/(4*c)
                    bounds=_clip(*bounds,A,B)
                else:
                    bounds=_clip(*bounds,-A,-B)
                if bounds is None:break
            if bounds is None:continue
            L,H=bounds
            if not a and not b:
                cand=[(L,H,t)]
            else:
                ends=[L,H]
                if a>0:
                    z=-b/(2*a)
                    if L<z<H:ends.append(z)
                cand=[(z,z,a*z*z+b*z+t) for z in set(ends)]
            for l,h,e in cand:
                if best is None or e<best:
                    best=e;rows=[]
                if e==best:
                    rows.append(((l,h),tuple(x[i:j+1])))
    assert best is not None
    return best,tuple(sorted(set(rows)))

def band_profile(points,mu,center,probs=None):
    """Exact finite-law evaluation at a fixed center; returns value and atom masses."""
    law=_law(points,probs);mu=F(mu);z=F(center)
    if mu<=0:raise ValueError("positive rate")
    c=2/mu
    terms=sorted(((x-z)**2,p,x) for x,p in law)
    P=S=F(0)
    for i,(cost,p,x) in enumerate(terms):
        P+=p;S+=p*cost
        tau=(2*c+S)/P
        if i+1==len(terms) or tau<=terms[i+1][0]:
            break
    w={x:p*max(F(0),tau-c0)/(2*c) for c0,p,x in terms}
    assert sum(w.values())==1
    energy=tau-sum(p*max(F(0),tau-c0)**2 for c0,p,x in terms)/(4*c)
    return energy,tuple(sorted(w.items()))

def two_atom_energy(mu,p,d):
    """Exact value and representative weights for a two-atom law (flat: endpoint representatives)."""
    mu,p,d=map(F,(mu,p,d))
    if min(mu,p,1-p)<=0 or d<0:raise ValueError("invalid law")
    c=2/mu;r=1-p
    A=c/(p*r)-d*d
    B=d*d-2*c/r
    C=c/r
    cand=[(C,F(0)),(A+B+C,F(1))]
    if A>0:
        t=-B/(2*A)
        if 0<t<1:cand.append((A*t*t+B*t+C,t))
    z=min(val for val,w in cand)
    return z,tuple(t for v,t in cand if v==z)
