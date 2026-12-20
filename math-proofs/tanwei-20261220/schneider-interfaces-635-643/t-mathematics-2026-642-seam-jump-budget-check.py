"""#642: author replay of regular jump contact and the sharp signature window."""
from itertools import combinations
from random import Random
from fractions import Fraction as Q
from analytic_seam_contact import add,scale,power
from seam_jump_budget import interface_certificate


def diagonal(v):
    return [[a if i==j else 0 for j in range(len(v))] for i,a in enumerate(v)]


def frame(A,T):
    n=len(A)
    return [[sum(T[i][k]*A[k][l]*T[j][l] for k in range(n) for l in range(n))
             for j in range(n)] for i in range(n)]


def rank_cases():
    rng=Random(642)
    count=0
    for n in (2,3,4,5):
        for rep in range(30):
            # Invertible moving tangent frames. Compare with coordinate-set
            # ranks rather than a second call to the matrix rank routine.
            T=[[int(i==j) if j<=i else rng.randrange(-2,3)
                for j in range(n)] for i in range(n)]
            supports=[{i for i in range(n) if rng.randrange(3)!=0} for _ in range(n+1)]
            mats=[frame(diagonal([int(i in I) for i in range(n)]),T) for I in supports]
            jump=[rng.randrange(2)==1 for _ in range(n+1)]
            h=[rng.randrange(-1,2) for _ in range(n)]
            G=frame(diagonal(h),T)
            out=interface_certificate(mats,jump,G)
            assert out["signature"]==(sum(v>0 for v in h),sum(v<0 for v in h),h.count(0))
            deficits=[]
            silent=[]
            for m in range(1,n+2):
                for ids in combinations(range(n+1),m):
                    u=set().union(*(supports[i] for i in ids))
                    if len(u)<m:
                        deficits.append(ids)
                        if not any(jump[i] for i in ids):
                            hm=[h[j] for j in range(n) if j not in u]
                            rs=(sum(v>0 for v in hm),sum(v<0 for v in hm),hm.count(0))
                            silent.append((ids,len(u),rs))
            assert out["positive_jump_slots"]==[i for i,j in enumerate(jump) if j and
                                                  all(i in I for I in deficits)]
            assert out["silent_blockers"]==silent
            count+=1
    print("120 moving-frame PSD/curvature certificate comparisons")


def df(f,i):
    return {a[:i]+(a[i]-1,)+a[i+1:]:c*a[i] for a,c in f.items() if a[i]}


def value(f,x):
    s=0
    for a,c in f.items():
        for xi,j in zip(x,a):
            c*=xi**j
        s+=c
    return s


def hess(f,x):
    return [[value(df(df(f,i),j),x) for j in range(len(x))] for i in range(len(x))]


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
    ans=Q(0)
    fac=1
    for i in range(1,d+1):
        fac*=i
    for mask in range(1<<d):
        ans+=(-1)**(d-mask.bit_count())*det(
            [[sum(mats[k][i][j] for k in range(d) if mask>>k&1)
              for j in range(d)] for i in range(d)])
    return ans/fac


def sharp_families():
    from math import factorial
    checked=0
    for p in range(1,5):
        for q in range(1,p+1):
            n=p+q
            d=n+1
            axes=[tuple(int(i==j) for i in range(d)) for j in range(d)]
            sq=[{tuple(2*a for a in e):Q(1)} for e in axes[:-1]]
            a,b=add(*sq[:p]),add(*sq[p:])
            g=add(a,scale(b,-1))
            s={axes[-1]:Q(1)}
            t=add(s,scale(g,-1))
            piece=add(scale(b,2),scale(power(t,3,d),-1))
            lower=[scale(f,Q(1,2)) for f in sq[p:]]+[piece]+[a]*p
            upper=[scale(f,Q(1,2)) for f in sq[p:]]+[scale(b,2)]+[add(b,s)]*p
            X=[diagonal([2*int(i==k) for i in range(n)]) for k in range(p,n)]
            X += [diagonal([0]*p+[8]*q)]+[diagonal([2]*n)]*p
            flags=[False]*(q+1)+[True]*p
            o=interface_certificate(X,flags,diagonal([2]*p+[-2]*q))
            assert o["silent_blockers"]==[(tuple(range(q+1)),q,(p,0,0))]
            assert not o["signature_window"] and not o["positive_jump_slots"]
            assert o["true_obstruction"] is None
            # Move one silent y-color to full trace jump: inside the optimal
            # signature window, a positive index is guaranteed.
            X[0]=diagonal([2]*n)
            flags[0]=True
            o=interface_certificate(X,flags,diagonal([2]*p+[-2]*q))
            assert o["signature_window"] and o["positive_jump_slots"]
            if d<=7:
                u=Q(1,30)
                lo,up=(Q(0),)*n+(-u,),(Q(0),)*n+(u,)
                assert md([hess(f,lo) for f in lower])==6*u*2**p*factorial(p)/factorial(d)
                assert md([hess(f,up) for f in upper])==0
                checked+=1
    print(f"10 sharp signature models; {checked} exact bulk-density pairs")


if __name__=="__main__":
    rank_cases()
    sharp_families()
