"""Exact UNRESTRICTED hidden-refresh certificates for the binary lag-k law.

Observed transition: Pr(b|x_1,...,x_k)=(1+eps*x_1*b)/2, x_i,b in {-1,+1}.
s denotes 1 minus the independent stationary hidden refresh probability.
This file uses only the Python standard library. It is not a solver for
general k-th order chains or for ordinary reversible hidden representations.

Example: python lag_refresh.py 3 1/1000 --bits 12
         python lag_refresh.py 2 1/4 --s 3/4 --r 1/3
"""
from fractions import Fraction as F
from itertools import product


def _parameters(k, eps, s):
    eps, s = F(eps), F(s)
    if not isinstance(k, int) or k < 1 or not 0 < eps < 1 or not 0 < s <= 1:
        raise ValueError("expected integer k>=1, 0<eps<1, 0<s<=1")
    return eps, s


def coefficients(k, eps, s):
    """The nonnegative |z_d| in the recurrence, d=1,...,k."""
    eps, s = _parameters(k, eps, s)
    return [eps/s]+[eps*(1-s)/s**d for d in range(2, k+1)]


def margin(k, eps, s, r):
    """Nonnegative implies the all-word certificate and allows compilation."""
    r = F(r)
    if not 0 < r < 1:
        raise ValueError("expected 0<r<1")
    return 1-r-sum(u/r**i for i, u in enumerate(coefficients(k,eps,s)))


def observed(word,k,eps):
    eps,_ = _parameters(k,eps,1)
    if not set(word) <= {-1,1}:
        raise ValueError("expected signs -1 and +1")
    out = F(1, 2**len(word))
    for a,b in zip(word,word[k:]):
        out *= 1+eps*a*b
    return out


def signed_probability(word,k,eps,s):
    """Actual signed word probability, one O(k) update per lag-k pair."""
    u = coefficients(k,eps,s)
    if not set(word) <= {-1,1}:
        raise ValueError("expected signs -1 and +1")
    v = [F(1)]*k
    for a,b in zip(word,word[k:]):
        v = [v[0]+a*b*sum(t*x for t,x in zip(u,v))]+v[:-1]
    return v[0]/2**len(word)


def _trim(a):
    while a and not a[-1]:
        a.pop()
    return a


def _remainder(a,b):
    a = a[:]
    while len(a) >= len(b):
        c,n = a[-1]/b[-1],len(a)-len(b)
        for i,x in enumerate(b):
            a[n+i] -= c*x
        _trim(a)
    return a


def _polyval(a,x):
    y = F(0)
    for v in reversed(a):
        y = y*x+v
    return y


def _variations(chain,x):
    vals = [y for f in chain if (y:=_polyval(f,x))]
    return sum(a*b<0 for a,b in zip(vals,vals[1:]))


def classify_radii(radii):
    """Decide uniform nonnegativity for a signed causal recurrence box.

    With initial Z_j=1 for j<=0 and Z_j=Z_{j-1}+sum c_{j,d}Z_{j-d},
    independently varying any real |c_{j,d}|<=radii[d-1] is safe iff this
    returns 'strict' or 'endpoint'. Exact Sturm count for rational radii.
    """
    u = [F(x) for x in radii]
    if any(x<0 for x in u):
        raise ValueError("expected nonnegative radii")
    _trim(u)
    if not u:
        return "strict"
    if len(u)==1:
        return "strict" if u[0]<1 else "endpoint" if u[0]==1 else "infeasible"
    p = [-x for x in reversed(u)]+[F(-1)]
    p[-2] += 1
    chain = [p,[i*p[i] for i in range(1,len(p))]]
    while (a:=_remainder(chain[-2],chain[-1])):
        chain.append([-x for x in a])
    roots = _variations(chain, F(0)) - _variations(chain, F(1))
    return {0:"infeasible",1:"endpoint",2:"strict"}[roots]


def classify(k,eps,s):
    """Return 'infeasible', 'endpoint', or 'strict' via exact Sturm count."""
    return classify_radii(coefficients(k,eps,s))


def rational_floor(k,eps,s):
    """Find a strict rational certificate; exact boundary may be irrational."""
    if classify(k,eps,s)!="strict":
        raise ValueError("rational_floor requires strict feasibility")
    u = coefficients(k,eps,s)
    lo,hi = F(0),F(1)
    while True:
        r = (lo+hi)/2
        if 1-r>sum(x/r**i for i,x in enumerate(u)):
            return r
        derivative = -1+sum(i*x/r**(i+1) for i,x in enumerate(u) if i)
        if derivative>0:
            lo = r
        else:
            hi = r


def obstruction(k,eps,s,limit=None):
    """Negative cylinder for infeasible s; optional limit on recurrence steps.

    Returns (word, exact_probability), or None if the budget was exhausted.
    """
    if classify(k,eps,s)!="infeasible":
        raise ValueError("obstruction requires infeasibility")
    u = coefficients(k,eps,s)
    v,n = [F(1)]*k,0
    while limit is None or n<limit:
        n += 1
        v = [v[0]-sum(x*y for x,y in zip(u,v))]+v[:-1]
        if v[0]<0:
            word = tuple((-1)**(i//k) for i in range(k+n))
            return word,v[0]/2**(k+n)
    return None


def bracket(k,eps,bits=20):
    """Exact rational enclosure of minimal s, of width <=2**(-bits)."""
    eps,_ = _parameters(k,eps,1)
    if not isinstance(bits,int) or bits<0:
        raise ValueError("expected a nonnegative integer number of bits")
    if k==1:
        return eps,eps
    lo,hi = F(0),F(1)
    for _ in range(bits):
        m = (lo+hi)/2
        d = classify(k,eps,m)
        if d=="endpoint":
            return m,m
        if d=="strict":
            hi = m
        else:
            lo = m
    return lo,hi


def compile_hmm(k,eps,s,r=None):
    """Stationary signed residual q realized as sparse deterministic-emission HMM.

    State keys are (sign_context, phase) and the emitted sign is its final sign.
    Output (stationary_weights, row_dictionaries); the freshened law p is
    obtained by adding (1-s)*stationary_weights to every row scaled by s.
    Endpoint compilation requires a supplied exact rational floor if this
    interface is used. The proof also covers general real endpoint floors.
    k=1 at its endpoint is compiled directly, without a positive floor.
    """
    eps,s = _parameters(k,eps,s)
    if k==1 and s==eps:
        states = ((-1,),1),((1,),1)
        pi = {i:F(1,2) for i in states}
        return pi,{i:{i:F(1)} for i in states}
    if r is None:
        r = rational_floor(k,eps,s)
    r = F(r)
    if margin(k,eps,s,r)<0:
        raise ValueError("invalid floor")
    u = coefficients(k,eps,s)
    sums = [sum(u[i]/r**i for i in range(j)) for j in range(1,k+1)]
    pi,rows = {},{}
    for word in product((-1,1),repeat=k):
        for j in range(1,k+1):
            key = word,j
            pi[key] = r**(j-1)*(1-r if j<k else 1)/2**k
            row = rows[key] = {}
            for b in (-1,1):
                w = word[1:]+(b,)
                for state,weight in [((w,min(j+1,k)),r/2),
                                     ((w,1),(1+word[0]*b*sums[j-1]-r)/2)]:
                    row[state] = row.get(state,F(0))+weight
    return pi,rows


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("k",type=int)
    parser.add_argument("eps",type=F)
    parser.add_argument("--bits",type=int,default=20)
    parser.add_argument("--s",type=F)
    parser.add_argument("--r",type=F)
    ns=parser.parse_args()
    if ns.s is None:
        a,b=bracket(ns.k,ns.eps,ns.bits)
        print(f"s* in [{a}, {b}]; t* in [{1-b}, {1-a}]")
    else:
        d=classify(ns.k,ns.eps,ns.s)
        print(d)
        if ns.r is not None:
            print("floor margin",margin(ns.k,ns.eps,ns.s,ns.r))
        if d=="infeasible":
            cert=obstruction(ns.k,ns.eps,ns.s,limit=512)
            if cert is None:
                print("No negative word generated within 512 steps; Sturm excludes feasibility.")
            else:
                print("negative word", "".join("+" if x==1 else "-" for x in cert[0]), cert[1])
        elif d=="strict":
            print("rational floor",rational_floor(ns.k,ns.eps,ns.s))


if __name__=="__main__":
    main()
