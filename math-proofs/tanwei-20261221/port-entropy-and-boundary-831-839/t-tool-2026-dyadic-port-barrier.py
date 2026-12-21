"""A357: exact certificates for a rooted-tree multiport log-det boundary model.
Parents are (-1, p1, ..., pn-1), 0 <= p_i < i. No external dependencies.
'profile' predicts asymptotics; 'dyadic_bracket' certifies finite-window value
as log(det_D)-cost + [0, gap], with all three fields exact rational.
It is not a solver for arbitrary multiport blocks/Gram paths.
"""
from fractions import Fraction as Q
from decimal import Decimal, localcontext
from math import isqrt, log

def profile(parent):
    p = tuple(parent)
    if not p or p[0] != -1 or any(not isinstance(j, int) or not 0 <= j < i
                                  for i,j in enumerate(p[1:],1)):
        raise ValueError("expected (-1,p1,...), with each parent before its child")
    depth = [0]*len(p)
    for i,j in enumerate(p[1:],1):
        depth[i] = 1+depth[j]
    s = [Q(1)]*len(p)
    for i in range(len(p)-1,0,-1):
        s[p[i]] += s[i]/2
    c = [s[0]]+[u/2 for u in s[1:]]
    return tuple(depth), tuple(c), s[0], sum(s[1:],Q(0))

def geometry(parent):
    p = tuple(parent)
    profile(p)
    n = len(p)
    q = [[0]*n for _ in p]
    for i,j in enumerate(p[1:],1):
        q[i] = q[j][:]
        q[i][i] += 1
    minus = [-1]+[0]*(n-1)
    plus = [1]+[0]*(n-1)
    z = q+[minus,plus]
    for i in range(1,n):
        z.append(q[i][:])
        z[-1][i] += 1
    edges = ((0,n),(0,n+1))+tuple(e for i in range(1,n)
                 for e in ((p[i],i),(i,n+1+i)))
    return tuple(edges),tuple(tuple(row) for row in z)

def grounded_data(parent, weights):
    p = tuple(parent)
    profile(p)
    n = len(p)
    w = tuple(map(Q,weights))
    if len(w) != 2*n or min(w)<0:
        raise ValueError("expected two nonnegative weights per vertex")
    d = [[Q(0)]*n for _ in p]
    g = [[Q(0)]*n for _ in p]
    for v in range(n):
        a,b = w[2*v:2*v+2]
        d[v][v] += a+b
        g[v][v] = a-b
        if v:
            u = p[v]
            d[u][u] += a
            d[u][v] = d[v][u] = -a
            g[u][v] = -a
    return d,g

def invdet(d):
    n = len(d)
    rows = [[Q(x) for x in row]+[Q(i==j) for j in range(n)]
            for i,row in enumerate(d)]
    det = Q(1)
    for j in range(n):
        # Used only on D positive definite; leading principal pivots are positive.
        pivot = rows[j][j]
        if pivot <= 0:
            raise ValueError("grounded block not positive definite")
        det *= pivot
        rows[j] = [x/pivot for x in rows[j]]
        for i in range(n):
            if i != j and rows[i][j]:
                c = rows[i][j]
                rows[i] = [a-c*b for a,b in zip(rows[i],rows[j])]
    return det,[row[n:] for row in rows]

def value_gradient(parent, delta, weights):
    """Return exact (det D, positive penalty, gradient of log(det D)-penalty)."""
    p,delta,w = tuple(parent),Q(delta),tuple(map(Q,weights))
    if not 0 <= delta < 1:
        raise ValueError("expected 0 <= delta < 1")
    n = len(p)
    edges,z = geometry(p)
    d,g = grounded_data(p,w)
    det,h = invdet(d)
    step = [[sum(h[i][j]*g[j][k] for j in range(n)) for k in range(n)]
            for i in range(n)]
    energy_loss = sum(g[i][k]*step[i][k] for i in range(n) for k in range(n))
    q = [tuple(a-b for a,b in zip(z[i],step[i])) for i in range(n)] + list(z[n:])
    grad = []
    for i,j in edges:
        var = (h[i][i] if i<n else 0) + (h[j][j] if j<n else 0)
        if i<n and j<n:
            var -= 2*h[i][j]
        grad.append(var+(1-delta)*sum((a-b)**2 for a,b in zip(q[i],q[j]))-1)
    return det,delta*sum(w)+(1-delta)*energy_loss,tuple(grad)

def sqrtceil(k):
    s = isqrt(k)
    return s+int(s*s!=k)

def boxes(parent):
    """Exact boxes for optimum normalized x and beta, valid at delta<=1/2."""
    p = tuple(parent)
    profile(p)
    n = len(p)
    kids = [0]*n
    for v in p[1:]:
        kids[v] += 1
    K = [n]+[0]*(n-1)
    for i,j in enumerate(p[1:],1):
        K[i] = 4*sqrtceil(2*n*K[j])+2*n*(1+kids[i])**2
    return tuple((Q(k,2),Q(sqrtceil(2*n*k))) for k in K)

def limit_constants(parent, digits=60):
    p = tuple(parent)
    dep,c,power,coef2 = profile(p)
    with localcontext() as ctx:
        ctx.prec = digits
        z = [Decimal(u.numerator)/Decimal(u.denominator) for u in c]
        x=[z[0]/2]
        for i,j in enumerate(p[1:],1):
            x.append((2*x[j]*z[i]).sqrt())
        const = sum(u*(u.ln()-1) for u in z)
        const += (Decimal(coef2.numerator)/Decimal(coef2.denominator))*Decimal(2).ln()
    return tuple(x),const

def dyadic_bracket(parent, step=24, digits=70):
    """delta=2^(-step*2^height), step positive even; exact tangent certificate."""
    p = tuple(parent)
    dep,c,power,coef2 = profile(p)
    if not isinstance(step,int) or step<=0 or step%2:
        raise ValueError("step must be a positive even integer")
    exp = step << max(dep)
    delta = Q(1,1<<exp)
    t = [1<<(exp>>d) for d in dep]
    spl = [isqrt(s) for s in t]
    xs,_ = limit_constants(p,digits)
    x = list(map(Q,xs))
    w = tuple(u*t[i] for i,u in enumerate(x) for _ in range(2))
    det,cost,g = value_gradient(p,delta,w)
    gap=Q(0)
    for i,(bx,beta) in enumerate(boxes(p)):
        a,b = g[2*i:2*i+2]
        gx = t[i]*(a+b)
        gb = Q(spl[i],2)*(a-b)
        gap += max(-x[i]*gx,(bx-x[i])*gx)+beta*abs(gb)
    assert gap >= 0
    return dict(delta=delta, power=power, det=det, cost=cost, gap=gap,
                normalized_det=det/Q(1<<(exp*power.numerator//power.denominator)),
                weights=w)

if __name__=="__main__":
    for p in ((-1,),(-1,0),(-1,0,1),(-1,0,0),(-1,0,0,1,1)):
        q=dyadic_bracket(p)
        print("parent",p,"power",q["power"],
              "normalized value",log(q["normalized_det"])-float(q["cost"]),
              "certified gap",float(q["gap"]))
