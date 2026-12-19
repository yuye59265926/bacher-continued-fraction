"""Reversible reflection pressure intervals, arbitrary reachable block dimensions.

Dependencies beside this file: reversible_memory.py (A62), and the
dyadic root helper in entropy_pressure.py (A63). Standard library only.
Supports rational P, pi, labels or independent emissions (A62 format).
Uses HS exterior norms; singular blocks are allowed. An interval for
the rate requires strictly positive effective P. Zero terms are pruned.

CLI: python reflected_pressure.py MODEL.json 8 --degree 2 --weight 3
Degree=2, weight=3 certifies the predictive entropy-gap root exponent.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations
import json
from reversible_memory import ReversibleMemory
from entropy_pressure import floor_root_grid


def _mul(A,B):
    columns=tuple(zip(*B))
    return tuple(tuple(sum(x*y for x,y in zip(row,col)) for col in columns) for row in A)


def _transpose(A):
    return tuple(zip(*A))


def _I(n):
    return tuple(tuple(Q(i==j) for j in range(n)) for i in range(n))


def _det(A):
    B=[list(row) for row in A]
    out=Q(1)
    for i in range(len(B)):
        j=next((r for r in range(i,len(B)) if B[r][i]),None)
        if j is None:
            return Q(0)
        if j!=i:
            out=-out
            B[j],B[i]=B[i],B[j]
        p=B[i][i]
        out*=p
        for j in range(i+1,len(B)):
            b=B[j][i]/p
            if b:
                B[j]=[u-b*v for u,v in zip(B[j],B[i])]
    return out


def _inverse(A):
    n=len(A)
    B=[list(row)+list(iden) for row,iden in zip(A,_I(n))]
    for i in range(n):
        j=next(r for r in range(i,n) if B[r][i])
        B[i],B[j]=B[j],B[i]
        v=B[i][i]
        B[i]=[b/v for b in B[i]]
        for j in range(n):
            if j!=i and (v:=B[j][i]):
                B[j]=[a-v*b for a,b in zip(B[j],B[i])]
    return tuple(tuple(row[n:]) for row in B)


def _wedge(A,rows,cols):
    return tuple(tuple(_det(tuple(tuple(A[i][j] for j in J) for i in I)) for J in cols)
                 for I in rows)


class ReflectedPressure:
    def __init__(self,model,degree=2,weight=3):
        if (not isinstance(degree,int) or degree<1 or not isinstance(weight,int)
                or weight<0):
            raise ValueError("need integer degree>=1 and integer weight>=0")
        self.model,self.degree,self.weight=model,degree,weight
        self.ids={a:tuple(i for i,x in enumerate(model.labels) if x==a) for a in model.symbols}
        self.slots={a:tuple(combinations(range(len(model.basis[a])),degree)) for a in model.symbols}
        self.live=tuple(a for a in model.symbols if self.slots[a])
        f={a:tuple(v for v,_ in model.basis[a]) for a in self.live}
        gram={a:tuple(tuple(model.inner(v,w) for w in f[a]) for v in f[a]) for a in self.live}
        inv0={a:_inverse(g) for a,g in gram.items()}
        self.gram={a:_wedge(gram[a],self.slots[a],self.slots[a]) for a in self.live}
        self.inv={a:_inverse(g) for a,g in self.gram.items()}
        self.transfer={}
        for a in self.live:
            for b in self.live:
                imgs=tuple(model.step(a,w) for w in f[b])
                coords=_mul(inv0[a],tuple(tuple(model.inner(v,w) for w in imgs) for v in f[a]))
                self.transfer[a,b]=_wedge(coords,self.slots[a],self.slots[b])
        self.D=sum(map(len,self.slots.values()))
        ratios=[p/model.pi[j] for row in model.P for j,p in enumerate(row)]
        self.alpha,self.beta=min(ratios),max(ratios)
        p_block={a:sum(model.pi[i] for i in self.ids[a]) for a in self.live}
        gamma={a:1/min(model.pi[i] for i in self.ids[a]) for a in self.live}
        if self.alpha:
            for a in self.live:
                gamma[a]=min(gamma[a],self.beta/(self.alpha*p_block[a]))
        self.reflection_sum=sum(len(self.slots[a])*gamma[a]**weight for a in self.live)
        self.merge_upper=max(((self.beta*p_block[a]/self.alpha)**weight
                              for a in self.live),default=Q(0)) if self.alpha else None
        self.cross_bound=min(Q(1),max((self.hs(T,a,b) for (a,b),T in self.transfer.items()),default=Q(0)))

    def hs(self,M,a,b):
        if a not in self.gram or b not in self.gram:
            return Q(0)
        adj_times=_mul(self.inv[b],_mul(_transpose(M),_mul(self.gram[a],M)))
        return sum(row[i] for i,row in enumerate(adj_times))

    def term(self,w):
        if not w:
            raise ValueError("need a nonempty word")
        if any(a not in self.live for a in w):
            return Q(0)
        M=_I(len(self.slots[w[0]]))
        for a,b in zip(w,w[1:]):
            M=_mul(M,self.transfer[a,b])
        p=self.model.prob(w)
        return self.hs(M,w[0],w[-1])/p**self.weight if p else Q(0)

    def terms(self,k):
        if not isinstance(k,int) or k<1:
            raise ValueError("need positive integer k")
        def walk(r,first,last,row,M):
            if r==0:
                yield self.hs(M,first,last)/sum(row)**self.weight
                return
            for nxt in self.live:
                N=_mul(M,self.transfer[last,nxt])
                if not any(any(x) for x in N):
                    continue
                post=tuple(sum(x*self.model.P[i][j] for x,i in zip(row,self.ids[last]))
                           for j in self.ids[nxt])
                if any(post):
                    yield from walk(r-1,first,nxt,post,N)
        for a in self.live:
            start=tuple(self.model.pi[i] for i in self.ids[a])
            yield from walk(k-1,a,a,start,_I(len(self.slots[a])))

    def interval(self,k,bits=128,root_bits=30):
        if self.alpha<=0:
            raise ValueError("root interval requires strictly positive effective transition")
        if not isinstance(k,int) or k<2 or root_bits<0:
            raise ValueError("need k>=2 and nonnegative root_bits")
        if bits is None:
            lo=hi=sum(self.terms(k),Q(0))
        else:
            if not isinstance(bits,int) or bits<0:
                raise ValueError("bits must be nonnegative or None")
            scale=1<<bits
            a=b=0
            for t in self.terms(k):
                floor,tail=divmod(t.numerator*scale,t.denominator)
                a+=floor
                b+=floor+bool(tail)
            lo,hi=Q(a,scale),Q(b,scale)
        root_l_pow=lo/self.reflection_sum if self.reflection_sum else Q(0)
        root_h_pow=hi*self.cross_bound/self.alpha**self.weight
        D=1<<root_bits
        l=Q(floor_root_grid(root_l_pow,k-1,root_bits),D)
        def upper(value,exponent):
            z=floor_root_grid(value,exponent,root_bits)
            return Q(z,D) if Q(z,D)**exponent==value else Q(z+1,D)
        h=min(upper(root_h_pow,k),upper(hi*self.merge_upper,k-1))
        return dict(sum_lower=lo,sum_upper=hi,reflection_power=k-1,disjoint_power=k,
                    rho_lower=l,rho_upper=h,reflection_sum=self.reflection_sum,
                    merge_upper_constant=self.merge_upper)


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("model_json")
    parser.add_argument("k",type=int)
    parser.add_argument("--degree",type=int,default=2)
    parser.add_argument("--weight",type=int,default=3)
    parser.add_argument("--bits",type=int,default=128)
    parser.add_argument("--root-bits",type=int,default=30)
    a=parser.parse_args()
    try:
        with open(a.model_json,encoding="utf-8") as f:
            model=ReversibleMemory(**json.load(f,parse_float=str))
        out=ReflectedPressure(model,a.degree,a.weight).interval(a.k,a.bits,a.root_bits)
        print(json.dumps(out,default=str))
    except (ValueError,ZeroDivisionError,OSError) as exc:
        parser.error(str(exc))


if __name__=="__main__":
    main()
