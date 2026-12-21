"""A296: exact simulation and pooled cubic readout for signed matching networks.

This does not operate an apparatus. Vertices: root 0; group i has leaves
1+2*i (+) and 2+2*i (-). Groups are indexed 0,...,2*m-1.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations


def _q(x):
    if isinstance(x,float):
        raise ValueError("use exact rational data")
    return F(x)


def signed_table(m,matching):
    if type(m) is not int or m<1:
        raise ValueError("positive integer matching size required")
    done=set()
    H={}
    for i,j,sign in matching:
        if i==j or not (0<=i<2*m and 0<=j<2*m) or i in done or j in done or sign not in (-1,1):
            raise ValueError("expected a signed perfect matching on 2m groups")
        done.update((i,j))
        H[tuple(sorted((i,j)))]=sign
    if len(done)!=2*m:
        raise ValueError("matching must be perfect")
    return H


def weights(m,matching=None,beta=2,theta=2):
    """Full positive unit-mass graph. matching=None produces known L_0."""
    B,t=_q(beta),_q(theta)
    if m<1 or B<=0 or not (0<t<2*B):
        raise ValueError("require 0<theta<2beta and m>=1")
    H={} if matching is None else signed_table(m,matching)
    s=2*m
    out={}
    for i in range(s):
        u,v=1+2*i,2+2*i
        out[0,u]=out[0,v]=F(i+1)
        out[u,v]=F(s+1-i,2)
    for i,j in combinations(range(s),2):
        sign=H.get((i,j),0)
        for a in (0,1):
            for b in (0,1):
                u,v=1+2*i+a,1+2*j+b
                out[u,v]=B-(t/2)*sign*(-1)**(a+b)
    assert min(out.values())>0
    return out


def cubic(W,root_increases=None):
    """-(d/dt)^3 return at t=0 from exact L e_root energy; masses all 1.

    root_increases maps actual leaf index to a nonnegative calibrated increase.
    """
    cur={uv:_q(x) for uv,x in W.items()}
    for v,x in (root_increases or {}).items():
        x=_q(x)
        if (0,v) not in cur or x<0:
            raise ValueError("only known root edges with nonnegative increases")
        cur[0,v]+=x
    rootcol={v:-w for (u,v),w in cur.items() if u==0}
    rootcol[0]=-sum(rootcol.values())
    return sum(w*(rootcol[u]-rootcol[v])**2 for (u,v),w in cur.items())


@dataclass(frozen=True)
class Pool:
    groups: tuple
    increments: dict  # group -> calibrated increase on its plus root edge
    exponents: dict   # group pair -> exponent before denominator clearing
    maximum_pair_exponent: int


def pool(groups):
    groups=tuple(sorted(set(groups)))
    if not groups or any(type(i) is not int or i<0 for i in groups):
        raise ValueError("nonempty group subset required")
    k=len(groups)
    e={u:2*k*k*i+i*i for i,u in enumerate(groups)}
    expo={(u,v):e[u]+e[v] for u,v in combinations(groups,2)}
    assert len(set(expo.values()))==len(expo)
    return Pool(groups,{u:F(1,3**j) for u,j in e.items()},expo,max(expo.values(),default=0))


def decode(plan,cubic_difference,theta=2):
    """Decode all signed group pairs from one exact cubic increment vs L_0."""
    t=_q(theta)
    if t<=0:
        raise ValueError("theta must be positive")
    c=_q(cubic_difference)*3**plan.maximum_pair_exponent/t
    if c.denominator!=1:
        raise ValueError("not an exact encoded integer")
    allowed={plan.maximum_pair_exponent-e:u for u,e in plan.exponents.items()}
    n=c.numerator
    out=dict.fromkeys(plan.exponents,0)
    k=0
    while n:
        d=n%3
        if d==2:
            d=-1
        if d:
            if k not in allowed:
                raise ValueError("unassigned digit in cubic encoding")
            out[allowed[k]]=d
        n=(n-d)//3
        k+=1
    return out


def batch_cover(n,k):
    """Integer pool sizes <=k; covers every unordered pair, for known n groups."""
    if n<2 or not 2<=k<=n:
        raise ValueError("require 2<=k<=n")
    if k==n:
        return (tuple(range(n)),)
    chunk=k//2
    blocks=[tuple(range(j,min(j+chunk,n))) for j in range(0,n,chunk)]
    return tuple(x+y for x,y in combinations(blocks,2))


def pivot_matching(m,oracle):
    """Deterministic signed-pair learner, exactly m^2 worst-case query upper."""
    rem=list(range(2*m))
    transcript=[]
    match=[]
    while rem:
        a=rem[0]
        for b in rem[1:]:
            sign=oracle(a,b)
            if sign not in (-1,0,1):
                raise ValueError("oracle must return 0, -1 or +1")
            transcript.append((a,b,sign))
            if sign:
                match.append((a,b,sign))
                rem.remove(a)
                rem.remove(b)
                break
        else:
            raise ValueError("oracle did not describe a perfect matching")
    return tuple(match),tuple(transcript)
