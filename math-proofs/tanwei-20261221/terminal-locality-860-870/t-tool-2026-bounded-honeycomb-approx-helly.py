"""A384: bounded-image honeycomb lower control for approximate terminal tests."""
from fractions import Fraction as F

U=((F(1),F(0)),(F(-1,2),F(1,2)),(F(-1,2),F(-1,2)))
ZERO=(F(0),F(0))


def add(a,b): return a[0]+b[0],a[1]+b[1]
def sub(a,b): return a[0]-b[0],a[1]-b[1]
def mul(a,c): return a[0]*c,a[1]*c
def ip(a,b): return a[0]*b[0]+3*a[1]*b[1]
def sq(a): return ip(a,a)


def step(i):
    return mul(U[i%3],1 if i%2==0 else -1)


def P(i):
    k=i%6; out=ZERO
    for j in range(k):
        out=add(out,step(j))
    return out


def leaf(i):
    return add(P(i),sub(step(i-1),step(i)))


def build(n,M,distinct=True):
    """n inner vertices; endpoints -1,n, other leaf ids 0..n-1."""
    if not 2<=M<n: raise ValueError("need 2<=M<n")
    t=F(1,2048*(M+1)**2); s=1/(1-t/2); eta=t/100
    target={}
    for i in range(-1,n+1):
        x=P(i) if i in (-1,n) else leaf(i)
        jitter=(eta*F(i+2,n+3),F(0)) if distinct else ZERO
        target[i]=add(mul(x,s),jitter)
    return dict(n=n,M=M,t=t,scale=s,eta=eta,target=target)


def father_shift(i,flux):
    r=step(i); l=mul(step(i-1),-1)
    a,b=l[0],3*l[1]; c,d=r[0],3*r[1]; den=a*d-b*c
    p=-1-flux
    return ((p*d-b*flux)/den,(a*flux-p*c)/den)


def construct(D,fixed):
    """Construct an exact genuine placement for an arbitrary <=M pinned subset."""
    n,M,t,s=(D[k] for k in ("n","M","t","scale"))
    fixed=frozenset(fixed)
    if not fixed<=set(D["target"]) or len(fixed)>M:
        raise ValueError("subset outside the certified window")
    pinned=sorted(i for i in fixed if 0<=i<n)
    runs=[]
    for i in pinned:
        if not runs or i!=runs[-1][-1]+1: runs.append([])
        runs[-1].append(i)
    X={i:P(i) for i in (-1,n) if i in fixed}
    for run in runs:
        l,r=run[0],run[-1]
        if l==0 and -1 in fixed:
            start=F(-2)
        elif r==n-1 and n in fixed:
            start=F(1+2*(r-l))
        else:
            start=F(0)
        assert not (l==0 and r==n-1)
        for j in run: X[j]=add(P(j),mul(father_shift(j,start-2*(j-l)),t))
    inds=sorted(X)
    if not inds:
        X={i:ZERO for i in range(-1,n+1)}
    else:
        for i in range(-1,inds[0]): X[i]=X[inds[0]]
        for i in range(inds[-1]+1,n+1): X[i]=X[inds[-1]]
        for i,j in zip(inds,inds[1:]):
            for h in range(i+1,j):
                X[h]=add(X[i],mul(sub(X[j],X[i]),F(h-i,j-i)))
    for i in range(-1,n): assert sq(sub(X[i+1],X[i]))<=(1-3*t/4)**2
    for i in pinned: assert sq(sub(X[i],leaf(i)))<=(1-3*t/4)**2
    X={i:mul(x,s) for i,x in X.items()}
    for i in (-1,n):
        if i in fixed: X[i]=D["target"][i]
    Y={i:(D["target"][i] if i in fixed else add(X[i],(F(1,2),F(0)))) for i in range(n)}
    assert verify(D,fixed,X,Y)
    return X,Y


def verify(D,fixed,X,Y):
    n=D["n"]
    return (all((X[i] if i in (-1,n) else Y[i])==D["target"][i] for i in fixed)
            and all(sq(sub(X[i+1],X[i]))<1 for i in range(-1,n))
            and all(sq(sub(Y[i],X[i]))<1 for i in range(n)))


def global_lower(D):
    """Lower bound on the full-input optimum by unit stress."""
    n=D["n"]; F0=D["target"]
    val=ip(F0[-1],mul(step(-1),-1))+ip(F0[n],step(n-1))
    val+=sum(ip(F0[i],sub(step(i-1),step(i))) for i in range(n))
    return val/(2*n+1)
