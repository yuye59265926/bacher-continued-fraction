"""Exact order-two HMM refresh certificates. Python 3, standard library only.

Input is a stationary joint triple tensor D[a][b][c], with unit total mass
and all ordered-pair marginals positive. Rationals are int or strings such
as "3/8" (library also accepts Fraction). Discard unused labels first.
cone_data(D) exports the coefficients of the single SOCP described in #560.
check(D,t,u) verifies rational t and floors u, without any numerical solver.
realize(D,t,u) builds both the residual Q and the refreshed P exactly.
The JSON CLI reads {"D":...,"t":...,"u":...} on stdin.
"""
from fractions import Fraction as F
import json
import sys


def _f(x):
    if isinstance(x, float):
        raise TypeError("supply an exact rational, not a float")
    return F(x)


def _input(D):
    m = len(D)
    if not m or any(len(s) != m or any(len(r) != m for r in s) for s in D):
        raise ValueError("D must be a nonempty cubic joint triple tensor")
    D = [[[_f(v) for v in r] for r in s] for s in D]
    if any(v < 0 for s in D for r in s for v in r):
        raise ValueError("negative triple mass")
    p2 = [[sum(r) for r in s] for s in D]
    if any(v <= 0 for r in p2 for v in r):
        raise ValueError("all effective pair masses must be positive")
    if sum(map(sum, p2)) != 1 or any(
        p2[a][b] != sum(D[j][a][b] for j in range(m))
        for a in range(m) for b in range(m)
    ):
        raise ValueError("D must be stationary and have total mass 1")
    p = list(map(sum, p2))
    mu = [[v/p[a] for v in p2[a]] for a in range(m)]
    K = [[[v/p2[j][a] for v in D[j][a]] for a in range(m)]
         for j in range(m)]
    d = [[[K[j][a][b]-mu[a][b] for b in range(m)] for a in range(m)]
         for j in range(m)]
    active = [[any(d[j][a]) for a in range(m)] for j in range(m)]
    return m, p, p2, mu, K, d, active


def cone_data(D):
    """Return p, mu, K, d, active and tuples (j,a,b,p[a]*(-d[j][a][b])).

    For each tuple impose rotated cone
      u[j,a]*(K[j,a,b]-z*p[b]-u[a,b]) >= coefficient*tau**2,
    with both factors >=0. Also 0<=tau, tau**2<=z<=1, u>=0,
    u[inactive]=0, and mu[a,b]-z*p[b]-u[a,b]>=0. Maximize tau.
    No numerical solver is included; check() provides exact verification.
    """
    m,p,p2,mu,K,d,active = _input(D)
    return dict(p=p,mu=mu,K=K,d=d,active=active,negative=[
        (j,a,b,-p[a]*d[j][a][b])
        for j in range(m) for a in range(m) for b in range(m)
        if d[j][a][b]<0])


def _check(data,t,u):
    m,p,p2,mu,K,d,active = data
    t = _f(t)
    if not 0 <= t < 1 or len(u)!=m or any(len(r)!=m for r in u):
        raise ValueError("requires 0 <= t < 1 and an m by m floor matrix")
    u = [[_f(v) for v in r] for r in u]
    for a in range(m):
        for b in range(m):
            v = u[a][b]
            if v<0 or (not active[a][b] and v) or (t and active[a][b] and not v):
                raise ValueError(f"bad floor at {(a,b)}")
            if mu[a][b]-t*p[b] < v:
                raise ValueError(f"baseline floor violation at {(a,b)}")
    for j in range(m):
        for a in range(m):
            for b in range(m):
                if d[j][a][b] < 0:
                    v = K[j][a][b]-t*p[b]-u[a][b]
                    if v < 0 or u[j][a]*v < -t*p[a]*d[j][a][b]:
                        raise ValueError(f"rotated cone violation at {(j,a,b)}")
    return t,u


def check(D,t,u):
    """Return True for a valid exact certificate; raise on invalid input."""
    _check(_input(D),t,u)
    return True


def realize(D,t,u):
    """Return labels, (predecessor,current) states, pi, Q, P.

    For t=0 use the original pair chain. Otherwise inactive directions
    are dropped, except for a dummy (-1,b) at a directionless label b.
    """
    data = _input(D)
    m,p,p2,mu,K,d,active = data
    t,u = _check(data,t,u)
    if not t:
        states = [(a,b) for a in range(m) for b in range(m)]
        pi = [p2[a][b] for a,b in states]
        Q = [[K[a][b][e] if b==c else F(0) for c,e in states] for a,b in states]
        return dict(states=states,labels=[b for a,b in states],pi=pi,Q=Q,P=Q)
    states = []
    groups = []
    lam = {}
    for b in range(m):
        js = [a for a in range(m) if active[a][b]]
        if not js: js=[-1]
        groups.append(list(range(len(states),len(states)+len(js))))
        for a in js:
            states.append((a,b))
            lam[a,b] = 1+t*p[b]/u[a][b] if a>=0 else F(1)
    idx = {s:i for i,s in enumerate(states)}
    gamma = [p2[a][b]/lam[a,b] if a>=0 else F(1) for a,b in states]
    for g in groups:
        z = sum(gamma[i] for i in g)
        for i in g: gamma[i]/=z
    pi = [p[b]*gamma[i] for i,(a,b) in enumerate(states)]
    Q = []
    for j,a in states:
        row = [F(0)]*len(states)
        for b in range(m):
            X = mu[a][b]-t*p[b]+(lam[j,a]*d[j][a][b] if j>=0 else 0)
            let = X/(1-t)
            direct = ((X+t*p[b])/((1-t)*lam[a,b])
                      if (a,b) in idx else F(0))
            if direct: row[idx[a,b]]=direct
            assert let>=direct>=0
            for i in groups[b]:
                row[i] += (let-direct)*gamma[i]
        assert sum(row)==1
        Q.append(row)
    P = [[(1-t)*v+t*pi[i] for i,v in enumerate(row)] for row in Q]
    return dict(states=states,labels=[b for a,b in states],pi=pi,Q=Q,P=P)


def _cli():
    obj = json.load(sys.stdin)
    print(json.dumps(realize(obj["D"],obj["t"],obj["u"]), default=str))


if __name__ == "__main__":
    _cli()
