"""A220: exact worst strict predecessor for two geometric p-power phases.

Inputs r,s are the two p-power ratios in (0,1). The returned rational minimum
is a uniform-visibility threshold. At equality it does NOT decide recurrence
of the user's one orbit; physical tail depth can change the answer.
"""
from fractions import Fraction as Q
from itertools import combinations


def strict_below(W,z,r):
    while z>=W:
        z*=r
    return z


def phase_predecessor(x,y,r,s):
    x,y,r,s=map(Q,(x,y,r,s))
    if not (0<r<1 and 0<s<1 and r<=x<1 and s<=y<1):
        raise ValueError("use strictly subunit phase heads x in [r,1), y in [s,1)")
    best=max(x,y); cutoff=best/2
    A=x
    while A>=cutoff:
        best=max(best,A+strict_below(1-A,y,s))
        A*=r
    B=y
    while B>=cutoff:
        best=max(best,B+strict_below(1-B,x,r))
        B*=s
    return best


def coeffs(r,upper,lower):
    v=Q(1); out=[]
    while upper*v>=lower:
        out.append(v)
        v*=r
    return out


def finite_forms(r,s):
    r,s=map(Q,(r,s))
    beta=phase_predecessor(r,s,r,s)
    lower=max(r,s)
    wide_r=coeffs(r,beta,lower/2)
    wide_s=coeffs(s,beta,lower/2)
    mate_r=coeffs(r,beta,r*(1-beta))
    mate_s=coeffs(s,beta,s*(1-beta))
    pairs={(x,y) for x in wide_r for y in mate_s} | {(x,y) for x in mate_r for y in wide_s}
    pairs={(a,b) for a,b in pairs if a*r+b*s<1 and (a+b)*beta>lower}
    pairs.update(((Q(1),Q(0)),(Q(0),Q(1))))
    return beta,tuple(sorted(pairs))


def maximize_under_one(forms,x,y):
    return max(A*x+B*y for A,B in forms if A*x+B*y<1)


def canonical(a,b,c):
    if not a and not b:
        return None
    v=a if a else b
    return a/v,b/v,c/v


def exact_min_phase(r,s):
    """Return min strict predecessor, all minimizing arrangement vertices,
    and diagnostics (finite form count, number of evaluated vertices)."""
    r,s=map(Q,(r,s))
    beta,forms=finite_forms(r,s)
    raw=[(1,0,r),(1,0,beta),(0,1,s),(0,1,beta)]
    raw.extend((a,b,1) for a,b in forms)
    raw.extend((a-c,b-d,0) for (a,b),(c,d) in combinations(forms,2))
    lines={canonical(*map(Q,row)) for row in raw}
    lines.discard(None)
    vertices=set()
    for (a,b,c),(A,B,C) in combinations(lines,2):
        D=a*B-b*A
        if D:
            x,y=(c*B-b*C)/D,(a*C-c*A)/D
            if r<=x<=beta and s<=y<=beta:
                vertices.add((x,y))
    values={z:maximize_under_one(forms,*z) for z in vertices}
    m=min(values.values())
    return m,tuple(sorted(z for z,n in values.items() if n==m)),(len(forms),len(vertices))


if __name__=="__main__":
    print(exact_min_phase(Q(1,2),Q(1,3)))
