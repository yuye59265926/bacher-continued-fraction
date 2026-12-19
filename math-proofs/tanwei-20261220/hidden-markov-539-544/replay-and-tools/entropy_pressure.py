"""Rational pressure intervals for reversible two-dimensional block models.

Requires reversible_memory.py (A62) beside this file. All entries of
the effective hidden transition must be strictly positive, each
reachable prediction space must be 2D, every compressed block
determinant must be nonzero. Input rational JSON follows A62.
    python entropy_pressure.py MODEL.json 8 --bits 128 --root-bits 30
For supplied k, returns a certified interval for the entropy-gap
decay-rate base (not for the Shannon entropy value). Enumerates words.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
import json
from reversible_memory import ReversibleMemory


def _det(u,v,i,j):
    return u[i]*v[j]-u[j]*v[i]


def floor_root_grid(x,k,bits):
    """floor(2**bits * x**(1/k)) for a rational x>=0, by integer comparisons."""
    x=Q(x)
    if x<0 or k<1 or bits<0:
        raise ValueError("need x>=0, k>=1, bits>=0")
    v,d=x.numerator << (bits*k), x.denominator
    hi=1 << (max(0,v.bit_length()-d.bit_length()+k)//k+1)
    lo=0
    while hi-lo>1:
        h=(hi+lo)//2
        if h**k*d <= v:
            lo=h
        else:
            hi=h
    return lo


class PressureAudit:
    def __init__(self, model):
        self.model=model
        n=len(model.pi)
        if any(x<=0 for row in model.P for x in row):
            raise ValueError("effective transition must be strictly positive")
        if any(len(table)!=2 for table in model.basis.values()):
            raise ValueError("requires all reachable blocks to be 2D")
        f={a:tuple(v for v,w in model.basis[a]) for a in model.symbols}
        gram={}
        rows={}
        for a,(u,v) in f.items():
            gram[a]=model.inner(u,u)*model.inner(v,v)-model.inner(u,v)**2
            rows[a]=next((i,j) for i,j in combinations(range(n),2) if _det(u,v,i,j))
        self.det_square={}
        for a in model.symbols:
            i,j=rows[a]
            for b in model.symbols:
                u,v=(model.step(a,z) for z in f[b])
                det=_det(u,v,i,j)/_det(*f[a],i,j)
                if not det:
                    raise ValueError("every compressed transition must be nonsingular")
                self.det_square[a,b]=det*det*gram[a]/gram[b]
        ratios=[p/model.pi[j] for row in model.P for j,p in enumerate(row)]
        self.join_lo=min(self.det_square.values())/max(ratios)**3
        self.join_hi=max(self.det_square.values())/min(ratios)**3

    def terms(self,k):
        """Yield each ordinary word pressure contribution (exact rational)."""
        if not isinstance(k,int) or k<1:
            raise ValueError("a positive integer word length is required")
        m=self.model
        ix={a:tuple(i for i,x in enumerate(m.labels) if x==a) for a in m.symbols}

        def walk(r, a, states, row, factor):
            if r==0:
                yield factor/sum(row)**3
            else:
                for b in m.symbols:
                    nxt=ix[b]
                    q=tuple(sum(x*m.P[i][j] for i,x in zip(states,row)) for j in nxt)
                    yield from walk(r-1,b,nxt,q,factor*self.det_square[a,b])
        for a in m.symbols:
            states=ix[a]
            yield from walk(k-1,a,states,tuple(m.pi[j] for j in states),Q(1))

    def interval(self,k,bits=128,root_bits=30):
        if not isinstance(root_bits,int) or root_bits<0:
            raise ValueError("root_bits must be a nonnegative integer")
        if bits is None:
            lo=hi=sum(self.terms(k),Q(0))
        else:
            if not isinstance(bits,int) or bits<0:
                raise ValueError("bits must be a nonnegative integer or None")
            scale=1<<bits
            l=h=0
            for t in self.terms(k):
                floor,tail=divmod(t.numerator*scale,t.denominator)
                l+=floor; h+=floor+bool(tail)
            lo,hi=Q(l,scale),Q(h,scale)
        a,b=self.join_lo*lo,self.join_hi*hi
        D=1<<root_bits
        l=Q(floor_root_grid(a,k,root_bits),D)
        z=floor_root_grid(b,k,root_bits)
        h=Q(z,D) if Q(z,D)**k==b else Q(z+1,D)
        return dict(sum_lower=lo,sum_upper=hi,power_lower=a,power_upper=b,
                    rho_lower=l,rho_upper=min(Q(1),h))


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("model_json")
    parser.add_argument("k",type=int)
    parser.add_argument("--bits",type=int,default=128)
    parser.add_argument("--root-bits",type=int,default=30)
    a=parser.parse_args()
    try:
        with open(a.model_json,encoding="utf-8") as f:
            m=ReversibleMemory(**json.load(f,parse_float=str))
        out=PressureAudit(m).interval(a.k,a.bits,a.root_bits)
        print(json.dumps(out,default=str))
    except (ValueError,ZeroDivisionError,OSError) as exc:
        parser.error(str(exc))


if __name__=="__main__":
    main()
