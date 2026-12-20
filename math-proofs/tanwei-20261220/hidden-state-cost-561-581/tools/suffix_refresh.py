"""Exact causal reversion of finite-observation-memory laws (standard library).

A chain is given by positive conditional rows indexed by all length-k tuples
of alphabet indices 0,...,m-1. A successful cone certificate compiles the
residual hidden chain at s=1-t, where t is stationary independent refresh.
Certificate failure need not imply infeasibility. A negative residual word
does imply infeasibility. No claim of hidden reversibility/minimal size.

Example: python suffix_refresh.py       # k=3, binary, constructive demo
"""
from fractions import Fraction as F
from itertools import product


def solve(a,b):
    """One exact solution of a consistent rational rectangular system."""
    m,n=len(a),len(a[0])
    a=[list(row)+[x] for row,x in zip(a,b)]
    i=0
    piv=[]
    for j in range(n):
        q=next((q for q in range(i,m) if a[q][j]),None)
        if q is None:
            continue
        a[i],a[q]=a[q],a[i]
        d=a[i][j]
        a[i]=[x/d for x in a[i]]
        for h in range(m):
            if h!=i and (d:=a[h][j]):
                a[h]=[x-d*y for x,y in zip(a[h],a[i])]
        piv.append(j)
        i+=1
        if i==m:
            break
    if any(row[-1] for row in a[i:]):
        raise ValueError("inconsistent linear system")
    out=[F(0)]*n
    for h,j in enumerate(piv):
        out[j]=a[h][-1]
    return out


def stationary_projection(rows,initial):
    """Cesaro projection of a rational row; robust to recurrent components."""
    ids=list(initial)
    n=len(ids)
    q=[[F(i==j)-rows[key].get(state,F(0))
         for j,state in enumerate(ids)] for i,key in enumerate(ids)]
    b=[-sum(initial[ids[i]]*q[i][j] for i in range(n)) for j in range(n)]
    square_transpose=[[sum(q[i][l]*q[l][j] for l in range(n))
                       for i in range(n)] for j in range(n)]
    v=solve(square_transpose,b)
    out={z:initial[z]+sum(v[i]*q[i][j] for i in range(n))
         for j,z in enumerate(ids)}
    if min(out.values())<0 or sum(out.values())!=1:
        raise ArithmeticError("invalid stationary projection")
    return out


class SuffixChain:
    def __init__(self,k,table,mu=None):
        if type(k)!=int or k<1 or not table:
            raise ValueError("expected k>=1 and a nonempty table")
        self.k=k
        self.m=m=len(next(iter(table.values())))
        x=tuple(product(range(m),repeat=k))
        if m<2 or set(table)!=set(x):
            raise ValueError("table keys must be all alphabet-index k-tuples")
        self.table={u:tuple(F(p) for p in table[u]) for u in x}
        if any(len(row)!=m or min(row)<=0 or sum(row)!=1
               for row in self.table.values()):
            raise ValueError("conditional rows must be positive and sum to 1")
        self.states=x
        ids={u:i for i,u in enumerate(x)}
        n=len(x)
        mat=[[F(i==j) for j in range(n)] for i in range(n)]
        for j,u in enumerate(x):
            for b,p in enumerate(self.table[u]):
                mat[ids[u[1:]+(b,)]][j]-=p
        probs=solve(mat[:-1]+[[F(1)]*n],[F(0)]*(n-1)+[F(1)])
        self.prob={():F(1),**dict(zip(x,probs))}
        for u in x:
            for d in range(1,k):
                v=u[:d]
                self.prob[v]=self.prob.get(v,F(0))+self.prob[u]
        self.mu=tuple(self.prob[(b,)] for b in range(m)) if mu is None else tuple(F(p) for p in mu)
        if len(self.mu)!=m or min(self.mu)<=0 or sum(self.mu)!=1:
            raise ValueError("reference mu must be positive and sum to one")
        self.bprob={u:p/self.iid(u) for u,p in self.prob.items()}

    def iid(self,word):
        from math import prod
        return prod((self.mu[b] for b in word),start=F(1))

    def b(self,history,a):
        """p(a|history)/mu_a, history already truncated to length k."""
        if len(history)==self.k:
            return self.table[history][a]/self.mu[a]
        return self.prob[history+(a,)]/self.prob[history]/self.mu[a]

    def coefficients(self,history,a,s):
        """Signed recursion coefficients c_1,...,c_min(k,len(history))."""
        if not history:
            raise ValueError("first letter uses its own initialization")
        s=F(s)
        if not 0<s<=1:
            raise ValueError("expected 0<s<=1")
        x=tuple(history)[-self.k:]
        B=self.b(x,a)
        t=1-s
        return [(B-t*self.b((),a))/s]+[
            t*self.bprob[x[-(d-1):]]*(B-self.b(x[-(d-1):],a))/s**d
            for d in range(2,len(x)+1)]

    def observed(self,word):
        v=F(1)
        for j,a in enumerate(word):
            v*=self.b(tuple(word[max(0,j-self.k):j]),a)*self.mu[a]
        return v

    def signed_prefix(self,word,s):
        """Return Z_0,...,Z_n, q_s(word[:j])/mu(word[:j]), O(k) rational operations per symbol after construction."""
        s=F(s)
        if not 0<s<=1:
            raise ValueError("expected 0<s<=1")
        z=[F(1)]
        if not word:
            return z
        z.append(self.b((),word[0]))
        for j,a in enumerate(word[1:],1):
            cs=self.coefficients(word[max(0,j-self.k):j],a,s)
            z.append(sum(c*z[-d] for d,c in enumerate(cs,1)))
        return z

    def signed_probability(self,word,s):
        return self.iid(word)*self.signed_prefix(word,s)[-1]

    def relative_radius(self):
        return max(abs(p/self.mu[a]-1) for row in self.table.values()
                   for a,p in enumerate(row))

    def floor_data(self,s,r):
        """Return local simplex margins and initial-prefix margins.

        r is one rational floor or one per observed symbol. For each tuple
        (x,b), the j'th entry is the margin of phase j (starting at 1).
        A negative is rejection of this certificate only.
        """
        r=self._r(r)
        edges,initial={},{}
        for x in self.states:
            z=self.signed_prefix(x,s)
            initial[x]=[z[j]-r[x[j-1]]*z[j-1] for j in range(1,self.k+1)]
            for b in range(self.m):
                c=self.coefficients(x,b,s)
                scale=F(1)
                v=F(0)
                margins=[]
                for j,d in enumerate(c):
                    v+=d*scale
                    margins.append(v-r[b])
                    scale/=r[x[-1-j]]
                edges[x,b]=margins
        return edges,initial

    def _r(self,r):
        if isinstance(r,(list,tuple)):
            r=tuple(F(x) for x in r)
        else:
            r=(F(r),)*self.m
        if len(r)!=self.m or not all(0<x<1 for x in r):
            raise ValueError("floor must be in (0,1), scalar or per symbol")
        return r

    def compile_hmm(self,s,r):
        """Certified residual q: (stationary probabilities, sparse row dicts).

        State (x,j) emits x[-1]. To generate p instead, scale rows by s and
        add (1-s) times stationary mass to each row.
        """
        s=F(s)
        r=self._r(r)
        edges,init_check=self.floor_data(s,r)
        if any(min(v)<0 for v in edges.values()) or any(min(v)<0 for v in init_check.values()):
            raise ValueError("given cone not certified; no infeasibility conclusion")
        initial,rows={},{}
        for x in self.states:
            z=self.signed_prefix(x,s)
            scale=self.iid(x)
            for j in range(1,self.k+1):
                start=x,j
                initial[start]=scale*(z[-j]-r[x[-j]]*z[-j-1] if j<self.k else z[-j])
                scale*=r[x[-j]]
                row=rows[start]={}
                for b in range(self.m):
                    y=x[1:]+(b,)
                    for dest,p in [((y,min(j+1,self.k)),self.mu[b]*r[b]),
                                   ((y,1),self.mu[b]*edges[x,b][j-1])]:
                        row[dest]=row.get(dest,F(0))+p
                if sum(row.values())!=1 or min(row.values())<0:
                    raise ArithmeticError("bad stochastic row")
        return stationary_projection(rows,initial),rows


def uniform_margin(k,mu_min,eps,s,r=None):
    """One rational sufficient margin; nonnegative certifies all the models.

    Uses tightened longest-lag coefficient and the k>=2 formula in #573.
    Also checks the one-letter initialization. No converse is claimed.
    """
    mu_min,eps,s=F(mu_min),F(eps),F(s)
    if type(k)!=int or k<2 or not 0<mu_min<=F(1,2) or not 0<=eps<1 or not 0<s<=1:
        raise ValueError("expected k>=2, valid mu_min, eps, s")
    r=F(k-1,k) if r is None else F(r)
    if not 0<r<1:
        raise ValueError("floor must satisfy 0<r<1")
    t=1-s
    d=[F(1),(1+t)*eps/s]
    for j in range(2,k+1):
        gamma=(1-mu_min*(1-eps)**k/(1+eps)**(k-1)) if j==k else 1
        d.append(2*t*eps*gamma*(1+eps)**(j-1)/(s**j*r**(j-1)))
    return min(1-eps-r,d[0]-r-sum(d[1:]))


def tangent_table(mu,k,g,eps):
    """Exact positive stationary table realizing a fixed-marginal direction.

    g[x][b] is the desired first derivative of K(b|x)/mu[b] at eps=0.
    Requires two centering equalities (fresh symbol and old context) and
    |g|<=1. Returns (conditional table, stationary k-blocks, scale delta).
    """
    mu=tuple(F(x) for x in mu)
    eps=F(eps)
    m=len(mu)
    if m<2 or min(mu)<=0 or sum(mu)!=1 or type(k)!=int or k<1 or not 0<=eps<1:
        raise ValueError("invalid mu, k or eps")
    xs=tuple(product(range(m),repeat=k))
    if set(g)!=set(xs):
        raise ValueError("incomplete direction table")
    from math import prod
    base={x:prod((mu[i] for i in x),start=F(1)) for x in xs}
    g={x:tuple(F(v) for v in g[x]) for x in xs}
    if any(len(row)!=m or max(abs(v) for v in row)>1 or
           sum(p*v for p,v in zip(mu,row)) for row in g.values()):
        raise ValueError("direction rows must be centered and in [-1,1]")
    if any(sum(base[x]*g[x][b] for x in xs) for b in range(m)):
        raise ValueError("direction must center under iid contexts")
    j={y:sum(mu[a]*g[(a,)+y[:-1]][y[-1]] for a in range(m)) for y in xs}
    h={y:F(0) for y in xs}
    for _ in range(k):
        for y in xs:
            h[y]+=j[y]
        j={y:sum(mu[a]*j[(a,)+y[:-1]] for a in range(m)) for y in xs}
    M=max(abs(v) for v in h.values())
    delta=eps/(1+eps*M)
    pi={x:base[x]*(1+delta*h[x]) for x in xs}
    table={x:tuple(mu[b]*(1+delta*g[x][b]/(1+delta*h[x])) for b in range(m))
           for x in xs}
    return table,pi,delta


def extremal_direction(mu,k):
    """A fixed-marginal tangent saturating the adverse long lag on a run."""
    mu=tuple(F(x) for x in mu)
    if len(mu)<2 or min(mu)<=0 or sum(mu)!=1 or type(k)!=int or k<2:
        raise ValueError("expected k>=2 and positive mu with >=2 symbols")
    a=mu.index(min(mu))
    alpha=mu[a]
    v=alpha**(k-1)
    c=-v*(1-2*alpha)/(1-v)
    h=[F(1) if b==a else -alpha/(1-alpha) for b in range(len(mu))]
    out={}
    for x in product(range(len(mu)),repeat=k):
        f=(F(-1) if x[0]==a else F(1)) if x[1:]==(a,)*(k-1) else c
        out[x]=tuple(f*z for z in h)
    return a,out


def main():
    k,eps,s=3,F(1,1000),F(1,3)
    table={x:((1+eps*(1-2*x[0]))/2,(1-eps*(1-2*x[0]))/2)
           for x in product(range(2),repeat=k)}
    chain=SuffixChain(k,table)
    print("uniform margin",uniform_margin(k,min(chain.mu),eps,s))
    pi,rows=chain.compile_hmm(s,F(2,3))
    print("certified states",len(rows),"stationary mass",sum(pi.values()),"refresh",1-s)


if __name__=="__main__":
    main()
