"""#643: exact author replay of curvature-ruling uncrossing."""
from fractions import Fraction as Q
from random import Random
from math import factorial
from analytic_seam_contact import add,scale,power
from maximal_ruling_bridge import maximal_ruling_bridge


def diag(v):
    return [[a if i==j else 0 for j in range(len(v))] for i,a in enumerate(v)]


def frame(A,T):
    n=len(T)
    return [[sum(T[i][k]*A[k][l]*T[j][l] for k in range(n) for l in range(n))
             for j in range(n)] for i in range(n)]


def diagonal_data(p,q,z,mode):
    n=p+q+z
    def proj(indices):
        return diag([int(i in indices) for i in range(n)])
    X,Y=proj(set(range(p))),proj(set(range(p,p+q)))
    G=diag([1]*p+[-1]*q+[0]*z)
    mats=[proj({i}) for i in range(p,p+q)] + [Y]
    mats += [proj({i}) for i in range(1,p)]
    if mode=="ruling":
        mats += [proj({1}) for _ in range(z)]
    else:
        mats += [proj({p+q+i}) for i in range(z)]
    return mats+[X], mats+[Y], [0]*n+[1], G


def bridge_checks():
    rng=Random(643)
    count=0
    for p,q,z in ((2,1,1),(2,2,1),(3,1,1),(2,1,2),(2,2,2)):
        n=p+q+z
        for rep in range(10):
            T=[[int(i==j) if j<=i else rng.randrange(-2,3)
                for j in range(n)] for i in range(n)]
            for mode in ("ruling","forced"):
                M,P,jump,G=diagonal_data(p,q,z,mode)
                M=[frame(t,T) for t in M]
                P=[frame(t,T) for t in P]
                G=frame(G,T)
                bound=n-z+1 if mode=="ruling" else n
                out=maximal_ruling_bridge(M,P,jump,G,"minus",range(n+1),bound)
                if mode=="ruling":
                    assert out["kind"]=="union_contact_defect"
                    assert len(out["ruling"])==z
                    assert out["codim_bound"]==n-z+1
                    assert out["delta"]==z+1
                else:
                    assert out["kind"]=="transverse_forced"
                    assert out["core"]==tuple(range(q+1)) and not out["ruling"]
                    assert out["flat_dim_lower_bound"]==1 and out["tangent_flat_dim"]==0
                # Same algebra in reversed physical orientation.
                out2=maximal_ruling_bridge(P,M,jump,frame(
                    diag([-1]*p+[1]*q+[0]*z),T),"plus",range(n+1),bound)
                assert out2==out
                count+=2
    print(f"{count} exact ruling/forced certificates under rational moving frames")


def diff(f,i):
    return {a[:i]+(a[i]-1,)+a[i+1:]:c*a[i] for a,c in f.items() if a[i]}


def ev(f,x):
    out=0
    for a,c in f.items():
        for xi,j in zip(x,a):
            c*=xi**j
        out+=c
    return out


def hs(f,x):
    return [[ev(diff(diff(f,i),j),x) for j in range(len(x))]
            for i in range(len(x))]


def det(A):
    M=[list(map(Q,r)) for r in A]
    out=Q(1)
    for j in range(len(M)):
        p=next((i for i in range(j,len(M)) if M[i][j]),None)
        if p is None:
            return Q(0)
        if p!=j:
            out=-out
            M[j],M[p]=M[p],M[j]
        out*=M[j][j]
        for i in range(j+1,len(M)):
            c=M[i][j]/M[j][j]
            for k in range(j,len(M)):
                M[i][k]-=c*M[j][k]
    return out


def md(mats):
    d=len(mats)
    ans=0
    for mask in range(1<<d):
        ans+=(-1)**(d-mask.bit_count())*det([
            [sum(mats[k][i][j] for k in range(d) if mask>>k&1)
             for j in range(d)] for i in range(d)])
    return ans/factorial(d)


def models():
    count=0
    for p,q,z in ((2,2,0),(2,2,1),(2,1,2),(3,1,1),(1,2,1)):
        d=p+q+z+1
        n=d-1
        sq=[{tuple(2*int(i==j) for j in range(d)):Q(1)} for i in range(n)]
        s={(0,)*n+(1,):Q(1)}
        a,b=add(*sq[:p]),add(*sq[p:p+q])
        t=add(s,scale(a,-1),b)
        f0=add(scale(b,2),scale(power(t,3,d),-1))
        prefix=[scale(f,Q(1,2)) for f in sq[p:p+q]]
        tail=[scale(f,Q(1,2)) for f in sq[1:p]+sq[p+q:]]
        minus=prefix+[f0]+tail+[a]
        plus=prefix+[scale(b,2)]+tail+[add(b,s)]
        h=Q(1,40)
        L,R=(Q(0),)*n+(-h,),(Q(0),)*n+(h,)
        assert md([hs(f,L) for f in minus])==12*h/factorial(d)
        assert md([hs(f,R) for f in plus])==0
        count+=2
        if z and p>=2:
            badminus=minus[:]
            badminus[-2]=scale(sq[1],Q(1,2))
            assert md([hs(f,L) for f in badminus])==0
            count+=1
    # Continuous but non-C1 graph g=|x|, f1=max(|x|,s)^2.
    X={(2,0,0):Q(1)}
    Y={(0,2,0):Q(1)}
    S2={(0,0,2):Q(1)}
    origin=(Q(0),)*3
    assert md([hs(f,origin) for f in (X,scale(X,Q(1,2)),scale(Y,Q(1,2)))])==0
    assert md([hs(f,origin) for f in (S2,scale(X,Q(1,2)),scale(Y,Q(1,2)))])==Q(1,3)
    print(f"{count+2} exact polynomial density checks (including one continuous corner)")


if __name__=="__main__":
    bridge_checks()
    models()
