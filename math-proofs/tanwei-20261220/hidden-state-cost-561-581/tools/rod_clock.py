"""Signed interval partitions and analytic refresh-limit certificates.

Pure standard library. See #574 for the all-word positivity proof and the
non-necessity of a particular submitted floor certificate. Bond intervals
are half-open integer pairs (i,j). A lag d activity at a word window of
d+1 symbols occupies its d bonds.

Run this file for the explicit aligned/frustrated three-lag comparison.
"""
from fractions import Fraction as F
from itertools import product
from math import prod


def partition(n,activities):
    """Exact disjoint-interval partition on n consecutive sites."""
    if not isinstance(n,int) or n<0:
        raise ValueError("expected nonnegative integer length")
    terms=[[] for _ in range(n+1)]
    for (i,j),x in activities.items():
        if not (isinstance(i,int) and isinstance(j,int) and 0<=i<j<=n):
            raise ValueError("invalid interval")
        terms[j].append((i,F(x)))
    out=[F(1)]
    for j in range(1,n+1):
        out.append(out[-1]+sum(x*out[i] for i,x in terms[j]))
    return out[-1]


def split_partition(n,A,E,keep):
    """Reference exponential Bernoulli split for activities keep^d*A+E."""
    keep=F(keep)
    if not 0<keep<1:
        raise ValueError("expected 0<keep<1")
    drop=1-keep
    def restricted(C,bits,flag):
        return {(i,j):x for (i,j),x in C.items() if all(b==flag for b in bits[i:j])}
    E={ij:F(v)/drop**(ij[1]-ij[0]) for ij,v in E.items()}
    out=F(0)
    for bits in product((0,1),repeat=n):
        ones=sum(bits)
        out+=keep**ones*drop**(n-ones)*partition(n,restricted(A,bits,1))*partition(n,restricted(E,bits,0))
    return out


def box_margin(radii,r=F(1,2)):
    """Sufficient interval-box margin; radii[d-1] bounds length d."""
    r=F(r)
    radii=[F(x) for x in radii]
    if not 0<r<1 or any(x<0 for x in radii):
        raise ValueError("expected 0<r<1 and nonnegative radii")
    return 1-r-sum(x/r**i for i,x in enumerate(radii))


def error_budget(keep,radii,r=F(1,2)):
    """Check allowable raw errors behind the positive Bernoulli splitting."""
    keep=F(keep)
    if not 0<keep<1:
        raise ValueError("expected 0<keep<1")
    return box_margin([F(x)/(1-keep)**d for d,x in enumerate(radii,1)],r)


def active_jet(jet):
    """Given {d:(first_nonzero_order,{d+1 word:lead})}, return exponent and tie.
    
    Omit identically zero lags; a zero supplied leading row is invalid.
    Stationarity centering can be checked by passing the result to RodModel.
    """
    data={}
    for d,(order,row) in jet.items():
        row={tuple(w):F(v) for w,v in row.items() if F(v)}
        if type(d)!=int or d<1 or type(order)!=int or order<1 or not row or any(len(w)!=d+1 for w in row):
            raise ValueError("invalid jet row")
        data[d]=(F(order,d),row)
    if not data:
        return None,{}
    eta=min(t for t,_ in data.values())
    return eta,{d:row for d,(t,row) in data.items() if t==eta}


class RodModel:
    def __init__(self,mu,beta):
        self.mu=tuple(F(x) for x in mu)
        m=len(self.mu)
        if m<2 or min(self.mu)<=0 or sum(self.mu)!=1:
            raise ValueError("expected a positive probability vector")
        self.alphabet=tuple(range(m))
        self.beta={}
        for d,row in beta.items():
            if type(d)!=int or d<1:
                raise ValueError("expected positive lag keys")
            tab={tuple(w):F(x) for w,x in row.items()}
            if any(len(w)!=d+1 or not set(w)<=set(self.alphabet) for w in tab):
                raise ValueError("lag row uses invalid words")
            tab={w:x for w,x in tab.items() if x}
            for u in set(w[:-1] for w in tab):
                if sum(p*tab.get(u+(i,),F(0)) for i,p in enumerate(self.mu)):
                    raise ValueError("lag is not centered over the newest symbol")
            for u in set(w[1:] for w in tab):
                if sum(p*tab.get((i,)+u,F(0)) for i,p in enumerate(self.mu)):
                    raise ValueError("lag is not centered over the oldest symbol")
            if tab:
                self.beta[d]=tab
        self.k=max(self.beta,default=1)

    def activity(self,w,S):
        d=len(w)-1
        return self.beta.get(d,{}).get(tuple(w),F(0))/S**d

    def prefixes(self,w,S):
        """Normalized interval partitions for prefixes of lengths 0,...,n."""
        S=F(S)
        if S<=0:
            raise ValueError("S must be positive")
        w=tuple(w)
        if not set(w)<=set(self.alphabet):
            raise ValueError("invalid word")
        v=[F(1)]
        for i,a in enumerate(w):
            v.append(v[-1]+sum(self.activity(w[i-d:i+1],S)*v[-d]
                               for d in self.beta if d<=i))
        return v

    def word_prob(self,w,S):
        return self.prefixes(w,S)[-1]*prod((self.mu[a] for a in w),start=F(1))

    def negative(self,S,max_length):
        """Find first negative word through this window only."""
        for n in range(1,max_length+1):
            for w in product(self.alphabet,repeat=n):
                z=self.word_prob(w,S)
                if z<0:
                    return w,z
        return None

    def floor_margins(self,S,r):
        """Exact margins for a scalar or a dictionary indexed by letters or pairs.

        Returns (worst simplex vertex, worst short initialization). Both
        nonnegative certify ALL words. Negative does not prove infeasibility.
        """
        S=F(S)
        if S<=0:
            raise ValueError("S must be positive")
        if isinstance(r,dict):
            r={k if isinstance(k,tuple) else (k,):F(v) for k,v in r.items()}
            L=len(next(iter(r),()))
        else:
            L=1
            r={(b,):F(r) for b in self.alphabet}
        if L not in (1,2) or set(r)!=set(product(self.alphabet,repeat=L)) or min(r.values())<=0 or max(r.values())>=1:
            raise ValueError("the complete floor table must have groups of length 1 or 2")
        H=max(self.k,self.k+L-2,L)
        a,b=F(1),F(1)
        for x in product(self.alphabet,repeat=H):
            z=self.prefixes(x,S)
            for n in range(L,H+1):
                b=min(b,z[n]-r[x[n-L:n]]*z[n-1])
            for letter in self.alphabet:
                w=x+(letter,)
                f=r[w[-L:]]
                upd,scale=F(1),F(1)
                for d in range(1,self.k+1):
                    upd+=self.activity(w[-d-1:],S)*scale
                    a=min(a,upd-f)
                    if d<self.k:
                        end=H-d+1
                        scale/=r[x[end-L:end]]
        return a,b

    def series(self,S):
        """Exact finite linear representation (initial, letter matrices, final)."""
        S=F(S)
        if S<=0:
            raise ValueError("S must be positive")
        histories=[x for n in range(self.k+1) for x in product(self.alphabet,repeat=n)]
        states=[(x,j) for x in histories for j in range(self.k)]
        ix={z:i for i,z in enumerate(states)}
        N=len(states)
        out={}
        for a,p in enumerate(self.mu):
            M=[[F(0)]*N for _ in states]
            for i,(x,j) in enumerate(states):
                t=(x+(a,))[-self.k:]
                if j+1<self.k:
                    M[i][ix[t,j+1]]+=p
                entry=(F(j==0)+
                       (self.activity(x[-(j+1):]+(a,),S) if len(x)>=j+1 else 0))
                M[i][ix[t,0]]+=p*entry
            out[a]=M
        return [F(i==ix[(),0]) for i in range(N)],out,[F(j==0) for x,j in states]

    def check_hmm(self,S,pi,P,labels):
        """Exact equivalence test of a supplied stationary rational HMM."""
        alpha,Ms,omega=self.series(S)
        pi=list(map(F,pi))
        P=[list(map(F,row)) for row in P]
        labels=tuple(labels)
        n,N=len(pi),len(alpha)
        if n<1 or len(P)!=n or len(labels)!=n or min(pi)<0 or sum(pi)!=1:
            return False
        if not set(labels)<=set(self.alphabet):
            return False
        if any(len(row)!=n or min(row)<0 or sum(row)!=1 for row in P):
            return False
        if any(sum(pi[i]*P[i][j] for i in range(n))!=pi[j] for j in range(n)):
            return False
        todo=[alpha+pi]
        basis={}
        end=omega+[F(-1)]*n
        while todo:
            v=todo.pop()
            for i,row in sorted(basis.items()):
                if (a:=v[i]):
                    v=[x-a*y for x,y in zip(v,row)]
            pivot=next((i for i,a in enumerate(v) if a),None)
            if pivot is None:
                continue
            if sum(x*y for x,y in zip(v,end)):
                return False
            v=[x/v[pivot] for x in v]
            basis[pivot]=v
            for b in self.alphabet:
                todo.append([sum(v[i]*Ms[b][i][j] for i in range(N)) for j in range(N)]+
                            [sum(v[N+i]*P[i][j] for i in range(n)) if labels[j]==b else F(0)
                             for j in range(n)])
        return True


def examples(aligned):
    amps=(F(1,4),F(1,2),F(1,4))
    beta={}
    for d,c in enumerate(amps,1):
        if aligned and d%2==0:
            c=-c
        beta[d]={w:c*(2*w[0]-1)*(2*w[-1]-1) for w in product(range(2),repeat=d+1)}
    return RodModel([F(1,2)]*2,beta)


def main():
    r={(a,b):F(3,5) if a==b else F(9,20) for a,b in product(range(2),repeat=2)}
    print("aligned S=2 at its sharp scalar floor",examples(True).floor_margins(2,F(1,2)))
    print("frustrated S=9/5 certified margins",examples(False).floor_margins(F(9,5),r))


if __name__=="__main__":
    main()
