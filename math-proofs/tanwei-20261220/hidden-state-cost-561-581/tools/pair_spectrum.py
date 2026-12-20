"""Exact pair-spectral invariants of stationary reflection-symmetric order-two laws.

Input D[j][a][b] is the chronological triple tensor. Zero-mass ordered pairs
are omitted. PSD center slices are checked exactly, but CP and ordinary
reversible realizability are NOT inferred. If an ordinary reversible
realization exists, its predictive nonzero spectrum is the window spectrum
with zeros removed. Uses standard library; optional charpoly uses SymPy.
CLI JSON: {"D":...,"charpoly":true} (optional).
"""
from fractions import Fraction as F
import json
import sys


def _f(v):
    if isinstance(v,float):raise TypeError("exact rationals required")
    return F(v)


def inertia(M):
    """Exact inertia by rational symmetric congruence."""
    A=[list(map(_f,r)) for r in M];pos=neg=zero=0
    if any(len(r)!=len(A) for r in A) or any(A[i][j]!=A[j][i] for i in range(len(A)) for j in range(i)):
        raise ValueError("need symmetric matrix")
    while A:
        n=len(A)
        i=next((i for i in range(n) if A[i][i]),None)
        if i is not None:
            J=[j for j in range(n) if j!=i]
            d=A[i][i];pos+=d>0;neg+=d<0
            A=[[A[j][k]-A[j][i]*A[i][k]/d for k in J] for j in J]
        else:
            pair=next(((i,j) for i in range(n) for j in range(i) if A[i][j]),None)
            if pair is None:zero+=n;break
            i,j=pair;d=A[i][j];J=[k for k in range(n) if k not in pair]
            pos+=1;neg+=1
            A=[[A[k][l]-(A[k][i]*A[j][l]+A[k][j]*A[i][l])/d for l in J] for k in J]
    return (pos,neg,zero)


def _columns(A):
    """Return original columns spanning the image."""
    if not A:return []
    M=[r[:] for r in A];p=[]
    for j in range(len(A[0])):
        i=next((i for i in range(len(p),len(M)) if M[i][j]),None)
        if i is None:continue
        k=len(p);M[k],M[i]=M[i],M[k]
        for i in range(k+1,len(M)):
            if M[i][j]:
                c=M[i][j]/M[k][j]
                M[i][j:]=[a-c*b for a,b in zip(M[i][j:],M[k][j:])]
        p.append(j)
        if len(p)==len(M):break
    return [[row[j] for row in A] for j in p]


def _analyze(D,forms=False):
    m=len(D)
    if not m or any(len(A)!=m or any(len(r)!=m for r in A) for A in D):
        raise ValueError("D must be cubic")
    D=[[list(map(_f,r)) for r in A] for A in D]
    if any(x<0 for A in D for r in A for x in r):raise ValueError("negative triple mass")
    p=[[sum(r) for r in A] for A in D]
    if sum(map(sum,p))!=1 or any(p[a][b]!=sum(D[j][a][b] for j in range(m))
                                for a in range(m) for b in range(m)):
        raise ValueError("invalid stationary triple table")
    if any(D[j][a][b]!=D[b][a][j] for a in range(m) for j in range(m) for b in range(m)):
        raise ValueError("not reflection symmetric")
    I=[(a,b) for a in range(m) for b in range(m) if p[a][b]]
    idx={z:i for i,z in enumerate(I)}
    rev=[idx[b,a] for a,b in I];n=len(I)
    T=[[F(0)]*n for _ in range(n)]
    basis=[];ranks=[]
    for a in range(m):
        J=[b for b in range(m) if p[a][b]]
        B=[[D[j][a][b] for b in J] for j in J]
        if inertia(B)[1]:raise ValueError("a center slice is not PSD")
        C=_columns(B);ranks.append(len(C))
        for u in C:
            v=[F(0)]*n
            for b,w in zip(J,u):v[idx[a,b]]=w
            basis.append(v)
    for i,(a,b) in enumerate(I):
        for c in range(m):
            if (b,c) in idx:T[i][idx[b,c]]=D[a][b][c]/p[a][b]
    H=[[sum((v[i]*w[rev[i]]/p[a][b] for i,(a,b) in enumerate(I)),F(0))
        for w in basis] for v in basis]
    pos,neg,z=inertia(H);r=len(basis)
    out=dict(pairs=I,window=T,slice_ranks=ranks,
             predictive_inertia=[pos,neg,0],nonzero_rank=pos+neg,
             zero_jordan_2=z,zero_jordan_1=n-r-z)
    if not forms:return out
    C=[[D[b][a][d] if a==c else F(0) for c,d in I] for a,b in I]
    q=[p[a][b] for a,b in I]
    K=[[sum((C[i][h]*C[rev[h]][j]/q[h] for h in range(n)),F(0))
        for j in range(n)] for i in range(n)]
    def center(A):
        r=[x/q[-1] for x in q]
        return [[A[i][j]-r[i]*A[-1][j]-r[j]*A[i][-1]+r[i]*r[j]*A[-1][-1]
                 for j in range(n-1)] for i in range(n-1)]
    return out,center(C),center(K)


def analyze(D):
    return _analyze(D)


def mixing_bracket(D,steps=24):
    """Exact rational interval for centered absolute spectral radius.
    It equals the best reversible hidden L2 rate when a realization exists.
    """
    if not isinstance(steps,int) or steps<0:raise ValueError("invalid steps")
    out,C,K=_analyze(D,True);n=len(C)
    if not any(any(r) for r in K):return F(0),F(0)
    lo,hi=F(0),F(1)
    for _ in range(steps):
        s=(lo+hi)/2
        good=all(inertia([[s*C[i][j]+sign*K[i][j] for j in range(n)]
                          for i in range(n)])[1]==0 for sign in [-1,1])
        if good:hi=s
        else:lo=s
    return lo,hi


def charpoly(window):
    """Optional SymPy; gives monic rational coefficients for pair-window T."""
    import sympy as S
    p=S.Matrix(window).charpoly()
    return [F(int(x.p),int(x.q)) for x in p.all_coeffs()]


def _cli():
    x=json.load(sys.stdin);out=analyze(x["D"])
    if x.get("charpoly"):out["window_charpoly"]=charpoly(out["window"])
    if "mixing_steps" in x:out["centered_radius_bracket"]=mixing_bracket(x["D"],x["mixing_steps"])
    print(json.dumps(out,default=str))


if __name__=="__main__":
    _cli()
