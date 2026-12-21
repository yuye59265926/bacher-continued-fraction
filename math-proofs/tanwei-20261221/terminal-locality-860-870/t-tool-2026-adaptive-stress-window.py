"""Rational force-window certificates on a leaf-pinned Euclidean caterpillar.

Vectors use a rational diagonal inner product. No dependencies beyond Python 3.
backbone puts one oriented force on each i -> i+1 edge. sides[i] contains
(target, outward force, nominal cap) for the terminal edges i -> terminal.
This is a certificate compiler, not an SOCP optimizer. Coordinates/caps must
be rational; irrational norms use proved outward enclosures (never floats).
"""
from fractions import Fraction as Q
from math import isqrt


def add(u, v):
    return tuple(a + b for a, b in zip(u, v, strict=True))


def sub(u, v):
    return tuple(a - b for a, b in zip(u, v, strict=True))


def mul(t, u):
    return tuple(t * a for a in u)


def dot(u, v, diag):
    return sum(d * a * b for d, a, b in zip(diag, u, v, strict=True))


def norm_interval(u, diag, bits=48):
    """Exact if norm rational; otherwise lo <= norm <= hi <= (1+2^-bits)lo."""
    x = Q(dot(u, u, diag))
    if x < 0 or bits < 1:
        raise ValueError("invalid squared norm or precision")
    a, b = isqrt(x.numerator), isqrt(x.denominator)
    if a*a == x.numerator and b*b == x.denominator:
        return Q(a, b), Q(a, b)
    # Pick a dyadic scale, then increase it until the relative error is small.
    k = max(0, bits + (x.denominator.bit_length() - x.numerator.bit_length())//2)
    while True:
        j = isqrt((x.numerator << (2*k)) // x.denominator)
        if j >= (1 << bits):
            return Q(j, 1 << k), Q(j+1, 1 << k)
        k += 1


def theta(h, L):
    """Squares of the two rational quarter-circle weights at position h."""
    j = h//L
    t = h/L-j
    u = (1-t*t)/(1+t*t)
    v = 2*t/(1+t*t)
    return {k: w*w for k,w in ((j-1,u),(j,v)) if w}


def certify(backbone, sides, diag, L, path_caps=None, bits=48):
    """Balance-check and exactly split one rational stress; report each load
    and cost-enclosure. Force-window length guarantees additionally require a
    bounded, active primal optimum (not tested by this routine).
    """
    diag, L = tuple(Q(d) for d in diag), Q(L)
    n = len(sides)
    if n == 0 or len(backbone) != n-1 or L <= 0 or not diag or min(diag) <= 0:
        raise ValueError("bad dimensions, lengths or metric")
    zero = (Q(0),)*len(diag)
    r = [zero] + [tuple(map(Q, v)) for v in backbone] + [zero]
    sides = [[(tuple(map(Q,p)), tuple(map(Q,g)), Q(c)) for p,g,c in row]
             for row in sides]
    caps = tuple(map(Q, path_caps)) if path_caps is not None else (Q(1),)*(n-1)
    if len(caps) != n-1 or any(c <= 0 for c in caps):
        raise ValueError("bad spine cap")
    sr = [norm_interval(v,diag,bits) for v in r]
    nn = [[norm_interval(g,diag,bits) for p,g,c in row] for row in sides]
    if any(c<=0 or len(p)!=len(diag) for row in sides for p,g,c in row):
        raise ValueError("bad leaf")
    height, ka = [Q(0)], []
    for i,row in enumerate(sides):
        f = zero
        for p,g,c in row:
            f = add(f,g)
        if f != sub(r[i],r[i+1]):
            raise ValueError("unbalanced at spine vertex %d" % i)
        S = sr[i][1] + sr[i+1][1]
        G = sum(hi for _,hi in nn[i])
        ka.append(min(Q(1),G/S) if S else Q(1))
        height.append(height[-1]+ka[-1])
    w = [theta(h,L) for h in height]
    out = {}
    def record(k):
        return out.setdefault(k, {"path":{},"leaf":{},"N":Q(0),"lo":Q(0),"hi":Q(0)})
    def charge(d,c,v):
        lo,hi = norm_interval(v,diag,bits)
        d["lo"] += c*lo
        d["hi"] += c*hi
    for i,c in enumerate(caps,1):
        if r[i] != zero:
            for k,t in w[i].items():
                d=record(k)
                f=mul(t,r[i])
                d["path"][i]=f
                charge(d,c,f)
    for i,row in enumerate(sides):
        summary = add(r[i],r[i+1])
        G = sum(hi for _,hi in nn[i])
        for k in w[i].keys() | w[i+1].keys():
            wl,wr=w[i].get(k,Q(0)),w[i+1].get(k,Q(0))
            m,d=(wl+wr)/2,(wl-wr)/2
            for j,((p,g,c),(_,hi)) in enumerate(zip(row,nn[i],strict=True)):
                f=add(mul(m,g),mul(d*hi/G,summary)) if G else zero
                if f!=zero:
                    q=record(k)
                    q["leaf"][i,j]=f
                    q["N"] += dot(p,f,diag)
                    charge(q,c,f)
    # Independent algebraic audits of each resulting dual certificate.
    for d in out.values():
        for i in set(d["path"]) | {j-1 for j in d["path"]} | {i for i,j in d["leaf"]}:
            f = sub(d["path"].get(i+1,zero),d["path"].get(i,zero))
            for j in range(len(sides[i])):
                f=add(f,d["leaf"].get((i,j),zero))
            if f!=zero:
                raise ArithmeticError("compiler produced an unbalanced piece")
    for i,v in enumerate(r[1:-1],1):
        f=zero
        for k in w[i]:
            f=add(f,out.get(k,{}).get("path",{}).get(i,zero))
        if f!=v:
            raise ArithmeticError("spine force lost")
    for i,row in enumerate(sides):
        for j,(p,g,c) in enumerate(row):
            f=zero
            for k in w[i].keys() | w[i+1].keys():
                f=add(f,out.get(k,{}).get("leaf",{}).get((i,j),zero))
            if f!=g:
                raise ArithmeticError("terminal force lost")
    obj=sum(dot(p,g,diag) for row in sides for p,g,c in row)
    if obj!=sum(d["N"] for d in out.values()):
        raise ArithmeticError("objective lost")
    dlo=sum(c*ab[0] for c,ab in zip(caps,sr[1:-1],strict=True))
    dhi=sum(c*ab[1] for c,ab in zip(caps,sr[1:-1],strict=True))
    lo=dlo+sum(c*ab[0] for row,ns in zip(sides,nn,strict=True)
               for (_,_,c),ab in zip(row,ns,strict=True))
    hi=dhi+sum(c*ab[1] for row,ns in zip(sides,nn,strict=True)
               for (_,_,c),ab in zip(row,ns,strict=True))
    positive = [k for k,d in out.items() if d["N"]>0]
    best=max(positive,key=lambda k:out[k]["N"]/out[k]["hi"],default=None)
    return {"pieces":out,"height":height,"kappa":ka,"N":obj,"D":(lo,hi),
            "spine_D":(dlo,dhi),"best":best}


def blocked_witness(cert, cap=1):
    """Return a balanced local witness, when certified; None is not feasibility."""
    k=cert["best"]
    if k is None:
        return None
    w=cert["pieces"][k]
    return w if w["N"]>Q(cap)*w["hi"] else None
