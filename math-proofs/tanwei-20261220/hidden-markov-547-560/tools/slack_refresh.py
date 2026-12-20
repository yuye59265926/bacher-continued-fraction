"""Rational half-sum repair and canonical-refresh log-program certificates.

Input exact second-order triple data, positive symmetric pair margins.
repair(slices) builds the repaired label-coordinate lower bounds from
prescribed factors. shifted(D,L) returns exact DNN tests and (when simple
diagonal dominance supplies factors) a canonical realization. With at most
four labels a DNN shifted slice is CP by Maxfield--Minc, but the code does
not solve unknown CP factors. kkt(D,L,lam,eta,nu) verifies a proposed
canonical optimum; general reversible optimality follows in dimensions <=4.
Higher-rank one-hot slack examples yield nonreversible upper certificates
from period_cusp. No claim about true mixing rates.

    python slack_refresh.py symmetric 5
    python slack_refresh.py asymmetric
    python slack_refresh.py shifted input.json

JSON shifted: triples, floors (coordinate lower bounds).
Use exact rational strings or integers. Stdlib only.
"""
from fractions import Fraction as Q
from itertools import product,combinations
from argparse import ArgumentParser
import json


def psd(A):
    A=[list(map(Q,r)) for r in A]
    for i in range(len(A)):
        b=A[i][i]
        if b<0:return False
        if not b:
            if any(A[i][j] for j in range(i+1,len(A))):return False
            continue
        for x in range(i+1,len(A)):
            for y in range(i+1,len(A)):
                A[x][y]-=A[x][i]*A[i][y]/b
    return True


def data(D):
    D=tuple(tuple(tuple(map(Q,r)) for r in M) for M in D)
    m=len(D)
    if not m or any(len(M)!=m or any(len(r)!=m or min(r)<0 for r in M)
                    or any(M[i][j]!=M[j][i] for i,j in combinations(range(m),2))
                    or not psd(M) for M in D):
        raise ValueError("need symmetric doubly nonnegative triple slices")
    p=tuple(tuple(sum(r) for r in M) for M in D)
    if sum(map(sum,p))!=1 or any(p[i][j]<=0 or p[i][j]!=p[j][i] for i,j in product(range(m),repeat=2)):
        raise ValueError("need normalized positive symmetric pair masses")
    mass=tuple(map(sum,p))
    mu=tuple(tuple(x/z for x in row) for z,row in zip(mass,p))
    C=tuple(tuple(tuple(D[a][i][j]/mass[a]-mu[a][i]*mu[a][j] for j in range(m))
                  for i in range(m)) for a in range(m))
    return dict(triples=D,pairs=p,mass=mass,means=mu,covariances=C)


def triple_factors(F):
    m=len(F)
    if not m or any(not S for S in F):
        raise ValueError('each active label needs a factor')
    F=tuple(tuple((Q(w),tuple(map(Q,r))) for w,r in S) for S in F)
    if any(w<=0 or len(r)!=m or min(r)<0 or sum(r)!=1 for S in F for w,r in S):
        raise ValueError('invalid probability factors')
    total=sum(w for S in F for w,r in S)
    return tuple(tuple(tuple(sum(w*r[i]*r[j] for w,r in S)/total
                             for j in range(m)) for i in range(m)) for S in F)


def canonical(F):
    D=triple_factors(F)
    B=data(D)
    z=sum(Q(w) for S in F for w,r in S)
    X=tuple((a,Q(w)/z,tuple(map(Q,r))) for a,S in enumerate(F) for w,r in S)
    if any(w<=0 or min(r)<0 or sum(r)!=1 for a,w,r in X):
        raise ValueError("invalid probability factors")
    P=tuple(tuple(r[b]*v*s[a]/B["pairs"][a][b] for b,v,s in X) for a,w,r in X)
    alpha=min(r[b]*s[a]/B["pairs"][a][b] for a,w,r in X for b,v,s in X)
    return dict(P=P,pi=tuple(w for a,w,r in X),labels=tuple(a for a,w,r in X),
                rays=tuple(r for a,w,r in X),alpha=alpha,triples=D)


def shifted(D,L):
    B=data(D)
    m=len(D)
    L=tuple(tuple(map(Q,r)) for r in L)
    if len(L)!=m or any(len(r)!=m or min(r)<0 for r in L):
        raise ValueError("incorrect floors")
    d=tuple(tuple(v-l for v,l in zip(u,r)) for u,r in zip(B["means"],L))
    if any(min(r)<0 for r in d):
        raise ValueError("floor above mean")
    G=tuple(tuple(tuple(B["covariances"][a][i][j]+d[a][i]*d[a][j] for j in range(m))
                  for i in range(m)) for a in range(m))
    dnn=tuple(all(min(row)>=0 for row in A) for A in G)
    dd=tuple(ok and all(row[i]>=sum(row)-row[i] for i,row in enumerate(A))
             for ok,A in zip(dnn,G))
    alpha=min(L[a][b]*L[b][a]/B["pairs"][a][b] for a,b in product(range(m),repeat=2))
    return dict(data=B,floors=L,slacks=d,shifted=G,dnn=dnn,
                cp_certified=tuple(ok and (m<=4 or di) for ok,di in zip(dnn,dd)),
                diagonal_dominance=dd,canonical_lower_bound=alpha if all(ok and (m<=4 or di)
                    for ok,di in zip(dnn,dd)) else None)


def compile_dd(X):
    if not all(X["diagonal_dominance"]):
        raise ValueError("need diagonally dominant shifted slices for explicit factors")
    F=[]
    for a,G in enumerate(X["shifted"]):
        d=X["slacks"][a]
        s=sum(d)
        mass=X["data"]["mass"][a]
        L=X["floors"][a]
        if not s:
            F.append([(mass,L)])
            continue
        S=[]
        for i,j in combinations(range(len(d)),2):
            if G[i][j]:
                S.append((4*mass*G[i][j]/s**2,
                          tuple(q+s*Q(k in (i,j),2) for k,q in enumerate(L))))
        for i in range(len(d)):
            diag=2*G[i][i]-sum(G[i])
            if diag:
                S.append((mass*diag/s**2,tuple(q+s*(k==i) for k,q in enumerate(L))))
        F.append(S)
    M=canonical(F)
    if M["triples"]!=X["data"]["triples"] or M["alpha"]<X["canonical_lower_bound"]:
        raise ArithmeticError("diagonal-dominance factor assembly failed")
    return M


def repair(F):
    B=data(triple_factors(F))
    m=len(F)
    L=tuple(tuple(min(Q(r[b]) for w,r in S) for b in range(m)) for S in F)
    d=tuple(tuple(v-z for v,z in zip(u,r)) for u,r in zip(B["means"],L))
    h=tuple(tuple(max(((-B["covariances"][a][b][c])/d[a][c] for c in range(m)
                      if B["covariances"][a][b][c]<0),default=Q(0))
                  for b in range(m)) for a in range(m))
    T=tuple(tuple(u-v for u,v in zip(uu,hh)) for uu,hh in zip(B["means"],h))
    Lp=tuple(tuple((u+v)/2 for u,v in zip(a,b)) for a,b in zip(L,T))
    upper=min(L[a][b]*T[b][a]/B["pairs"][a][b] for a,b in product(range(m),repeat=2))
    X=shifted(B["triples"],Lp)
    if not all(X["dnn"]) or min(Lp[a][b]*Lp[b][a]/B["pairs"][a][b]
                                 for a,b in product(range(m),repeat=2))<upper:
        raise ArithmeticError("repair invariant failed")
    X.update(old_floors=L,companion_floors=T,fixed_factor_upper=upper)
    return X


def kkt(X,lambdas,etas,nus=()):
    """Check KKT for the concave canonical log program; return its exact optimum."""
    if not all(X["dnn"]):
        raise ValueError("candidate is not feasible for the DNN program")
    L,d,B=X["floors"],X["slacks"],X["data"]
    m=len(L)
    if min(map(min,L))<=0:
        raise ValueError("log certificate requires positive floors")
    cap=min(L[a][b]*L[b][a]/B["pairs"][a][b] for a,b in product(range(m),repeat=2))
    grad=[[Q(0)]*m for _ in range(m)]
    total=Q(0)
    for a,b,v in lambdas:
        v=Q(v)
        if not 0<=a<=b<m or v<0 or v and L[a][b]*L[b][a]!=cap*B["pairs"][a][b]:
            raise ValueError("invalid block multiplier")
        grad[a][b]-=v;grad[b][a]-=v;total+=v
    for a,i,j,v in etas:
        v=Q(v)
        if not 0<=a<m or not 0<=i<j<m or v<0:
            raise ValueError("invalid covariance multiplier")
        if v:
            s=-B["covariances"][a][i][j]
            if s<=0 or d[a][i]*d[a][j]!=s:
                raise ValueError("covariance multiplier not tight")
            grad[a][i]+=v*L[a][i]/d[a][i];grad[a][j]+=v*L[a][j]/d[a][j]
    for a,b,v in nus:
        v=Q(v)
        if not 0<=a<m or not 0<=b<m or v<0 or v and d[a][b]:
            raise ValueError("mean multiplier not tight")
        grad[a][b]+=v
    if total!=1 or any(any(row) for row in grad):
        raise ValueError("unbalanced KKT multipliers")
    return cap


def _mm(A,B):
    return tuple(tuple(sum(x*y for x,y in zip(a,b)) for b in zip(*B)) for a in A)


def period_cusp(M,cycle):
    """Compress a one-hot-slack no-backtracking cycle into 2x2 signed blocks."""
    P,pi,E=M["P"],M["pi"],M["labels"]
    m=len(set(E))
    if list(E)!=[a for a in range(m) for _ in range(m)]:
        raise ValueError("need exactly m one-hot-indexed states in each label")
    k=len(cycle)
    if k<3 or any(cycle[j]==cycle[(j+2)%k] or cycle[j]==cycle[(j+1)%k] for j in range(k)):
        raise ValueError("need a no-backtracking closed cycle")
    a0=M["alpha"]
    B=((Q(1),0),(0,Q(1)));dB=((Q(0),0),(0,Q(0)))
    raw=[]
    for h in range(k):
        a,b,c=(cycle[(h+j)%k] for j in range(3))
        I=tuple(a*m+i for i in range(m) if i!=b)
        J=tuple(b*m+j for j in range(m) if j!=c)
        A=tuple((sum(P[x][y]-a0*pi[y] for y in J),P[x][b*m+c]-a0*pi[b*m+c])
                for x in I+(a*m+b,))
        if any(r!=A[0] for r in A[:-1]):
            raise ValueError("low rows are not aggregated consistently")
        A=(A[0],A[-1])
        if A[0][1] or min(A[0][0],A[1][0],A[1][1])<=0:
            raise ValueError("not a saturated lower-triangular reduced block")
        v=(-sum(pi[j] for j in J),-pi[b*m+c]);dA=(v,v)
        dB=tuple(tuple(x+y for x,y in zip(r,s)) for r,s in zip(_mm(dB,A),_mm(B,dA)))
        B=_mm(B,A)
        raw.append((A,dA))
    if B[0][0]!=B[1][1] or dB[0][1]>=0:
        raise ValueError("period is not a neutral cusp")
    return dict(period=B,derivative=dB,discriminant_derivative=4*B[1][0]*dB[0][1],
                cycle=tuple(cycle),blocks=tuple(raw))


def _examples(m,krows):
    L=tuple(tuple(q/m for q in row) for row in krows)
    d=tuple(tuple(Q(1,m)-x for x in row) for row in L)
    F=tuple(tuple((d[a][i]/(m*sum(d[a])),tuple(x+sum(d[a])*(j==i) for j,x in enumerate(L[a])))
                  for i in range(m)) for a in range(m))
    return L,canonical(F)


def symmetric(m,s=Q(1,2)):
    s=Q(s)
    if m<3 or not 0<s<1:
        raise ValueError("demo needs at least three labels and 0 < s < 1")
    L,M=_examples(m,[(1-s,)*m]*m)
    return dict(model=M,period=period_cusp(M,(0,1,2)))


def asymmetric():
    m=4
    k=(Q(1,2),Q(2,3),Q(1,2),Q(3,8))
    L,M=_examples(m,[tuple(k[(b-a)%m] for b in range(m)) for a in range(m)])
    X=shifted(M["triples"],L)
    la=[(a,b,Q(1,16) if a==b else Q(1,8)) for a in range(m) for b in range(a,m)]
    W={(0,1):Q(1,12),(0,2):Q(1,4),(1,2):Q(1,12),
       (0,3):Q(2,3),(1,3):Q(1,3),(2,3):Q(2,3)}
    r=[]
    for a in range(m):
        for (i,j),w in W.items():
            b,c=sorted(((a+i)%m,(a+j)%m))
            r.append((a,b,c,w/8))
    opt=kkt(X,la,r)
    return dict(model=M,kkt_optimum=opt,period=period_cusp(M,(0,1,3,2)))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("symmetric","asymmetric","shifted"))
    p.add_argument("item",nargs="?")
    a=p.parse_args()
    try:
        if a.mode=="symmetric" and a.item is not None:
            Z=symmetric(int(a.item))
        elif a.mode=="asymmetric" and a.item is None:
            Z=asymmetric()
        elif a.mode=="shifted" and a.item is not None:
            with open(a.item,encoding="utf-8") as fd:
                D=json.load(fd,parse_float=str)
            Z=shifted(D["triples"],D["floors"])
        else:
            raise ValueError("missing or unexpected argument")
        print(json.dumps(Z,default=str))
    except (ValueError,TypeError,KeyError,OSError) as e:
        p.error(str(e))


if __name__=="__main__":
    main()
