"""A274. Two-orbit exact fixed-cardinality cut sampler on binary affine grids.

compile_shell(n,k): n=2^d>=8, 0<=k<=n. Produces two +/-1 templates and an
exact rational mixing law. Sample with law.sample(rng.getrandbits).
Not a deterministic finite schedule or a claim of all higher moments.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from math import comb


def _choose(n,j):
    return comb(n,j) if 0<=j<=n else 0


def shell_sign_moment(n,k,j):
    """Expected sign product on j distinct labels of a uniform k-set."""
    if not (0<=k<=n and 0<=j<=n):
        raise ValueError("invalid size or degree")
    return F(sum((-1)**a*_choose(k,a)*_choose(n-k,j-a)
                 for a in range(j+1)),comb(n,j))


def _dimension(n):
    if not isinstance(n,int) or n<8 or n&(n-1):
        raise ValueError("require n=2^d>=8")
    return n.bit_length()-1


def _rebuild(n,k,maximize,trace=None):
    # Character sums A of assigned signs and B of still unassigned labels.
    A=[0]*n
    B=[n]+[0]*(n-1)
    signs=[]
    C=(0,0,0,0,n*(n-1)*(n-2)//24)
    for v in range(n):
        chi=[1-2*((g&v).bit_count()&1) for g in range(n)]
        t0=t1=t2=t3=0
        for c,a,b in zip(chi,A,B):
            aa,bb=a*a,b*b
            t0+=c*a*aa
            t1+=c*aa*b
            t2+=c*a*bb
            t3+=c*b*bb
        u=n-v
        numer=(t0,3*(t1-n*v),3*t2,t3-n*(3*u-2))
        assert all(x%(6*n)==0 for x in numer)
        E=tuple(x//(6*n) for x in numer)
        e=(0,)+E+(0,)
        opts=[]
        for s in (1,-1):
            r=k-int(s==-1)
            if not 0<=r<=u-1:
                continue
            Cnext=tuple(C[j]+s*e[j+1]-e[j] for j in range(5))
            exp=sum(Cnext[j]*shell_sign_moment(u-1,r,j)
                    for j in range(min(4,u-1)+1))
            opts.append((exp,s,r,Cnext))
        best=(max if maximize else min)(opts,key=lambda z:z[0])
        exp,s,k,C=best
        signs.append(s)
        for g,c in enumerate(chi):
            A[g]+=s*c
            B[g]-=c
        if trace is not None:
            trace.append((s,C,exp))
    assert k==0 and C[1:]==(0,0,0,0)
    return tuple(signs),C[0]


def _below(m,getrandbits):
    if m==1:
        return 0
    d=(m-1).bit_length()
    while True:
        x=getrandbits(d)
        if x<m:
            return x


def _basis(d,getrandbits):
    """Uniform ordered independent d-tuple, via incremental XOR elimination."""
    basis=[]
    piv=[0]*d
    while len(basis)<d:
        v=u=getrandbits(d)
        while u:
            i=u.bit_length()-1
            if not piv[i]:
                piv[i]=u
                basis.append(v)
                break
            u^=piv[i]
    return tuple(basis)


def _affine_negative(signs,basis,offset):
    """Return negative labels in Gray order under one affine pullback."""
    out=[]
    y=offset
    for i in range(len(signs)):
        if i:
            y^=basis[(i&-i).bit_length()-1]
        if signs[y]<0:
            out.append(i^(i>>1))
    return tuple(out)


@dataclass(frozen=True)
class ShellLaw:
    n: int
    k: int
    templates: tuple
    plane_sums: tuple
    weights: tuple

    def sample(self,getrandbits):
        """Unordered set as a tuple; requires independent uniform bit draws."""
        i=0
        if len(self.weights)==2:
            w=self.weights[0]
            i=int(_below(w.denominator,getrandbits)>=w.numerator)
        d=self.n.bit_length()-1
        return _affine_negative(self.templates[i],_basis(d,getrandbits),
                                getrandbits(d))


def compile_shell(n,k):
    """Same inclusion/sign moments through degree 4 as uniform k-shell."""
    _dimension(n)
    if not isinstance(k,int) or not 0<=k<=n:
        raise ValueError("invalid shell size")
    P=n*(n-1)*(n-2)//24
    target=P*shell_sign_moment(n,k,4)
    lo,L=_rebuild(n,k,False)
    if L==target:
        return ShellLaw(n,k,(lo,),(L,),(F(1),))
    hi,H=_rebuild(n,k,True)
    assert L<target<=H
    if H==target:
        return ShellLaw(n,k,(hi,),(H,),(F(1),))
    w=(H-target)/(H-L)
    return ShellLaw(n,k,(lo,hi),(L,H),(w,1-w))


def sample_mixture(laws,weights,getrandbits):
    """Rational shell mixture. All laws must have the same vertex count."""
    laws=tuple(laws)
    weights=tuple(map(F,weights))
    if (not laws or len(laws)!=len(weights) or
         any(l.n!=laws[0].n for l in laws) or
         any(w<0 for w in weights) or sum(weights)!=1):
        raise ValueError("invalid shell mixture")
    from math import lcm
    d=lcm(*(w.denominator for w in weights))
    u=_below(d,getrandbits)
    for law,w in zip(laws,weights):
        m=int(w*d)
        if u<m:
            return law.sample(getrandbits)
        u-=m
    raise AssertionError("unreachable")
