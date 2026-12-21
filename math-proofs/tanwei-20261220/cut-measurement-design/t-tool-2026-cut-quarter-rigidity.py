"""A277. Rigidity of strict-quarter finite cut designs + OA projection test.

n is graph vertex count (an anchored array has n-1 binary columns).
"OA required" is a reduction, not an OA existence claim.
All arithmetic necessary tests use integers/fractions only.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations
from math import comb


@dataclass(frozen=True)
class OAProbe:
    n: int
    runs: int
    complement_rank: int
    offdiag_absolute_inner_products: tuple
    possible: bool
    reason: str


def oa_projection_probe(n,B):
    """Necessary condition for an OA(B,n-1,2,4), with repeated rows allowed."""
    if n<5 or B<1:
        raise ValueError("require n>=5 and B>=1")
    M=comb(n,2)
    K=M+1
    r=B-K
    ss=tuple(s for s in range(n%2,n+1,2) if abs(2+s*s-n)<=2*r)
    def obj(ok,msg):
        return OAProbe(n,B,r,ss,ok,msg)
    if B%16:
        return obj(False,"array strength four requires 16 | B")
    if r<0:
        return obj(False,"degree-two feature columns require B >= K")
    if not ss:
        return obj(False,"projection leaves no allowed inner product")
    y=tuple(s*s-n for s in ss)
    cnt=B-1
    S=-2*M
    W=4*M*(r+1)
    mu=F(S,cnt)
    Wbar=F(W,cnt)
    if not y[0]<=mu<=y[-1]:
        return obj(False,"second moment outside allowed range")
    lo=max(t for t in y if t<=mu)
    hi=min(t for t in y if t>=mu)
    # Minimum second raw moment with prescribed mean on an ordered support
    # is the chord through its nearest lower/upper values; maximum is the
    # chord through its two extremes.
    if Wbar < (lo+hi)*mu-lo*hi or Wbar > (y[0]+y[-1])*mu-y[0]*y[-1]:
        return obj(False,"fourth moment incompatible with allowed support")
    if len(y)==2:
        a,b=y
        q=F(S-a*cnt,b-a)
        if q.denominator!=1:
            return obj(False,"two-support counts are not integers")
    if len(y)==3:
        for j,a in enumerate(y):
            b,c=(v for i,v in enumerate(y) if i!=j)
            q=F(W-(b+c)*S+b*c*cnt,(a-b)*(a-c))
            if q<0 or q.denominator!=1:
                return obj(False,"three-support counts are not nonnegative integers")
    # The complementary Gram has diagonal r, and off-diagonal values
    # -1-y/2. If r is not among them, interpolation on the sphere bounds B.
    ell=len(y)
    if r>0 and all(-2-v!=2*r for v in y):
        aps=comb(r+ell-1,ell)+comb(r+ell-2,ell-1)
        if B>aps:
            return obj(False,"interpolation dimension of residual sphere is too small")
    return obj(True,"not excluded by projection, moments and interpolation")


@dataclass(frozen=True)
class BudgetGate:
    n: int
    runs: int
    pair_slack: int
    rigidity_cutoff: int
    classification: str
    reason: str


def budget_gate(n,N):
    """Necessary gate for an equal-weight full graph Gram with lambda_min >1/4."""
    if n<5 or N<1:
        raise ValueError("require n>=5 and N>=1")
    M=comb(n,2)
    K=M+1
    P=K*K//4
    C=comb(K,2)
    slack=N*P-(N//2+1)*C
    cutoff=min(C-P,(n-1)*(K-n*n//4), M*(n-2))
    def out(c,msg):
        return BudgetGate(n,N,slack,cutoff,c,msg)
    if slack<0:
        return out("excluded","augmented-column distance budget")
    if N%2==0 or slack>=cutoff:
        return out("unclassified","outside strict odd rigidity window")
    if N%4!=3:
        return out("excluded","odd baseline incompatible with parity classes")
    a=oa_projection_probe(n,N+1)
    if not a.possible:
        return out("excluded",a.reason)
    return out("OA required","equivalent to an OA(N+1,n-1,2,4) in this window")


def power_four_candidates(n):
    """Not-excluded run counts up to n^2/2-1 for n=4^m>=16."""
    if n<16 or n&(n-1) or (n.bit_length()-1)%2:
        raise ValueError("require n=4^m>=16")
    M=comb(n,2)
    H=n*n//2
    return tuple(N for N in range(((M+16)//16)*16-1,H,16)
                 if budget_gate(n,N).classification!="excluded")


def array_after_empty(n,masks):
    """Certificate conversion at exact equal augmented-column distances.

    Return anchored (n-1)-bit rows of the completed OA, or raise.
    The input is one integer mask per equal-weight cut; order is arbitrary.
    """
    S=tuple(masks)
    N=len(S)
    if n<5 or N%16!=15:
        raise ValueError("need n>=5 and N=15 modulo 16")
    if any(not isinstance(s,int) or not 0<=s<1<<n for s in S):
        raise ValueError("cut mask out of range")
    full=(1<<n)-1
    A=tuple((s^(full if s&1 else 0))>>1 for s in S)+(0,)
    cols=[sum((x>>i&1)<<j for j,x in enumerate(A)) for i in range(n-1)]
    half=(N+1)//2
    for d in range(1,5):
        for J in combinations(range(n-1),d):
            w=0
            for j in J:
                w^=cols[j]
            if w.bit_count()!=half:
                raise ValueError("not a completed strength-four array")
    return A
