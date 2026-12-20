"""Author replay #567/A90. Uses standard library; exact charpoly tests use SymPy."""
from fractions import Fraction as F
from itertools import product
from contextlib import redirect_stdout
import io
import json
import sys
from pair_spectrum import analyze, inertia, charpoly, mixing_bracket, _cli


def matmul(A,B):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]


def rank(AA):
    A=[list(r) for r in AA];p=0
    for j in range(len(A[0])):
        i=next((i for i in range(p,len(A)) if A[i][j]),None)
        if i is None:continue
        A[p],A[i]=A[i],A[p]
        for i in range(p+1,len(A)):
            if A[i][j]:
                v=A[i][j]/A[p][j]
                A[i][j:]=[x-v*z for x,z in zip(A[i][j:],A[p][j:])]
        p+=1
    return p


def canonical(spokes):
    m=len(spokes)
    r=[];pi=[];lab=[]
    for a,R in enumerate(spokes):
        for w in R:
            r.append(w);pi.append(F(1,m*len(R)));lab.append(a)
    D=[[[sum(pi[i]*r[i][j]*r[i][b] for i,v in enumerate(lab) if v==a)
          for b in range(m)] for a in range(m)] for j in range(m)]
    P=[[m*m*pi[j]*r[i][b]*r[j][a] for j,b in enumerate(lab)] for i,a in enumerate(lab)]
    assert all(sum(row)==1 and min(row)>0 for row in P)
    return D,P,pi


def spike(m):
    return [[F(4,5*m)+(F(1,5) if i==j else F(0)) for j in range(m)] for i in range(m)]


def chop_zero(coeff):
    coeff=coeff[:]
    while coeff[-1]==0:coeff.pop()
    return coeff


def ambient_test(P,pi,x):
    R=[[-pi[a]/pi[-1] if i==len(pi)-1 else F(i==a) for i in range(len(pi))]
       for a in range(len(pi)-1)]
    U=[[pi[i]*P[i][j] for j in range(len(pi))] for i in range(len(pi))]
    S=[[x*pi[i] if i==j else F(0) for j in range(len(pi))] for i in range(len(pi))]
    RT=list(map(list,zip(*R)))
    return all(inertia(matmul(matmul(R,[[a+sgn*b for a,b in zip(s,t)]
                       for s,t in zip(S,U)]),RT))[1]==0 for sgn in [-1,1])


def invariants(D,P,pi,signature):
    R=analyze(D);W=R["window"];n=len(pi)
    assert R["predictive_inertia"]==list(signature)
    W2=matmul(W,W);W3=matmul(W2,W)
    assert rank(W)-rank(W2)==R["zero_jordan_2"]
    assert rank(W2)==rank(W3)==R["nonzero_rank"]
    assert chop_zero(charpoly(W))==chop_zero(charpoly(P))
    A=[[pi[i]*P[i][j] for j in range(n)] for i in range(n)]
    assert inertia(A)==(signature[0],signature[1],n-signature[0]-signature[1])
    lo,hi=mixing_bracket(D,12)
    assert ambient_test(P,pi,hi)
    if lo:assert not ambient_test(P,pi,lo)
    return R,lo,hi


def alias(P,p,k):
    L=list(range(len(p)))+[k]
    q=[p[a]/2 if a==k else p[a] for a in L]
    n=len(q);v=-P[k][k]/4
    R=[[P[a][b]/(2 if b==k else 1) for b in L] for a in L]
    for i,si in [(k,1),(n-1,-1)]:
        for j,sj in [(k,1),(n-1,-1)]:R[i][j]+=v*si*sj
    assert all(sum(r)==1 and min(r)>0 for r in R)
    assert all(q[i]*R[i][j]==q[j]*R[j][i] for i,j in product(range(n),repeat=2))
    return R,q,2*v


def full_and_singular():
    for m in [2,3,4]:
        D,P,p=canonical([spike(m)]*m)
        R,_,_=invariants(D,P,p,(m*(m+1)//2,m*(m-1)//2,0))
        assert R["zero_jordan_2"]==R["zero_jordan_1"]==0
    q=F(1,3);s=F(1,18)
    R0=[[q+2*s,q-s,q-s],[q-2*s,q+s,q+s]]
    D,P,p=canonical([R0,spike(3),spike(3)])
    R,lo,hi=invariants(D,P,p,(5,2,0))
    assert R["slice_ranks"]==[2,3,3] and R["zero_jordan_2"]==1 and R["zero_jordan_1"]==0
    P1,p1,e=alias(P,p,0)
    pp=charpoly(P);expected=[F(0)]*(len(pp)+1)
    for i,c in enumerate(pp):expected[i]+=c;expected[i+1]-=c*e
    assert charpoly(P1)==expected
    assert inertia([[p1[i]*P1[i][j] for j in range(len(p1))]
                    for i in range(len(p1))])==(5,3,1)
    return R,lo,hi


def controls():
    D=[[[F(1,2) if i==a==j else F(0) for j in range(2)] for a in range(2)] for i in range(2)]
    A=analyze(D)
    assert A["pairs"]==[(0,0),(1,1)] and A["predictive_inertia"]==[2,0,0]
    assert mixing_bracket(D,12)[1]==1
    D=[[[F(1,8)]*2 for _ in range(2)] for _ in range(2)]
    assert mixing_bracket(D,12)==(0,0)
    assert analyze(D)["zero_jordan_1"]==analyze(D)["zero_jordan_2"]==1
    p=F(1,2);P=[[F(3,4),F(1,4)],[F(1,4),F(3,4)]]
    D=[[[p*P[j][a]*P[a][b] for b in range(2)] for a in range(2)] for j in range(2)]
    A,lo,hi=invariants(D,P,[p,p],(2,0,0));assert lo<F(1,2)==hi
    # Positive reflection slices can be PSD but fail CP.
    m=5;eps=F(1,20);S=[[eps+(1 if i==j else F(3,5) if (i-j)%m in (1,4) else 0)
                          for j in range(m)] for i in range(m)]
    R=sum(S[0]);D=[[[S[j][b]/(m*m*R) for b in range(m)]
                   for _ in range(m)] for j in range(m)]
    assert analyze(D)["predictive_inertia"]==[15,10,0]
    assert sum((-1 if (i-j)%m in (1,4) else 1)*S[i][j]
               for i,j in product(range(m),repeat=2))==-F(3,4)
    std=sys.stdin
    try:
        d=[[[F(1,8)]*2 for _ in range(2)] for _ in range(2)]
        sys.stdin=io.StringIO(json.dumps(dict(D=d,charpoly=True,mixing_steps=15),default=str))
        s=io.StringIO()
        with redirect_stdout(s):_cli()
        o=json.loads(s.getvalue())
        assert o["centered_radius_bracket"]==["0","0"]
        assert o["window_charpoly"]==["1","-1","0","0","0"]
    finally:sys.stdin=std


if __name__=="__main__":
    R,lo,hi=full_and_singular();controls()
    print("PASSED #567/A90: full signature m=2,3,4; 9-window zero block of size 2; alias and CP boundary.")
    print("Singular example:",R["slice_ranks"],R["predictive_inertia"],lo,hi)
