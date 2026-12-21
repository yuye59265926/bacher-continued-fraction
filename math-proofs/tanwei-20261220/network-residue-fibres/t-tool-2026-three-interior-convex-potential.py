"""A292: exact no-tail two-port synthesis for any number of 3-interior paths.

Use positive real poles represented by exact rationals, matched residue
triples (left diagonal, right diagonal, cross). Endpoint square-root and
quadratic descriptors are exact, not floating fits of noisy data.
"""
from dataclasses import dataclass
from fractions import Fraction as F


def _q(x):
    if isinstance(x,float):
        raise ValueError("supply an exact rational, not float")
    return F(x)


def _read(poles,reps):
    p=tuple(map(_q,poles))
    r=tuple(tuple(map(_q,M)) for M in reps)
    if not p or p[0]<=0 or len(p)!=len(r) or not all(u<v for u,v in zip(p,p[1:])):
        raise ValueError("strictly increasing positive poles with matching rows required")
    if any(A<=0 or B<=0 or A*B<C*C for A,B,C in r):
        raise ValueError("invalid no-tail residue diagonals or PSD")
    return p,r


def _high(p,r,extra,direct):
    h=_q(direct)
    a=sum(A/x for x,(A,B,C) in zip(p,r))
    b=sum(B/x for x,(A,B,C) in zip(p,r))
    c=h+sum(C/x for x,(A,B,C) in zip(p,r))
    if h<0 or c<=0:
        raise ValueError("invalid direct or static coupling")
    if extra is None:
        return a+c,b+c,h
    u,v=map(_q,extra)
    if u<=a or v<=b or (u-a)*(v-b)!=c*c:
        raise ValueError("static positive zero mode failed")
    return u,v,h


@dataclass(frozen=True)
class Triplet:
    indices: tuple
    middle_mass: F     # negative of cross residue at the middle eigenvalue


def signed_row(t,p):
    i,j,k=t.indices
    a,b,c=p[i],p[j],p[k]
    m=t.middle_mass
    return m*(c-b)/(c-a), -m, m*(b-a)/(c-a)


@dataclass(frozen=True)
class Split:
    slots: tuple       # channel ids incident at this eigenvalue
    magnitudes: tuple
    A: F
    B: F
    polynomial: tuple | None  # for first left allocation, if not saturated


@dataclass(frozen=True)
class Plan:
    poles: tuple
    high: tuple        # two diagonals and nonnegative direct-edge magnitude
    channels: tuple
    splits: tuple


def _incidence(p,tris):
    out=[[] for _ in p]
    for j,t in enumerate(tris):
        for i,c in zip(t.indices,signed_row(t,p)):
            out[i].append((j,c))
    return out


def synthesize(poles,reps,*,high_diag=None,direct=0):
    """Exact 3-interior feasibility and one constructive plan, or ValueError."""
    p,r=_read(poles,reps)
    C=[M[2] for M in r]
    pref=mom=F(0)
    for x,c in zip(p,C):
        phi=x*pref-mom
        if phi<0 or (not phi and not c):
            raise ValueError("negative potential or zero cross at zero potential")
        pref+=c
        mom+=x*c
    if pref or mom:
        raise ValueError("zeroth and first cross moments must vanish")
    high=_high(p,r,high_diag,direct)
    w=C[:]
    t=[]
    while True:
        j=next((i for i,y in enumerate(w) if y<0),None)
        if j is None:
            break
        i=next(k for k in range(j-1,-1,-1) if w[k]>0)
        k=next(k for k in range(j+1,len(p)) if w[k]>0)
        a,b,c=p[i],p[j],p[k]
        mass=min(-w[j],w[i]*(c-a)/(c-b),w[k]*(c-a)/(b-a))
        tri=Triplet((i,j,k),mass)
        for i0,r0 in zip(tri.indices,signed_row(tri,p)):
            w[i0]-=r0
        t.append(tri)
    assert not any(w)
    for x,ci in enumerate(C):
        if ci:
            continue
        u=next(q for q,u in enumerate(t) if u.indices[0]<x<u.indices[2])
        old=t[u]
        i,j,k=old.indices
        a,b,c=p[i],p[j],p[k]
        assert x!=j
        if x<j:
            first=(x,j,k)
            s0=old.middle_mass*(c-b)/(c-p[x])
        else:
            first=(i,j,x)
            s0=old.middle_mass*(b-a)/(p[x]-a)
        A,B,_=r[x]
        theta=min(F(1,2),min(A,B)/(2*s0))
        t[u]=Triplet(old.indices,old.middle_mass*(1-theta))
        t.append(Triplet(first,old.middle_mass*theta))
        t.append(Triplet((i,x,k),s0*theta))
    dup=set()
    for inc,(A,B,Ci) in zip(_incidence(p,t),r):
        if len(inc)==1 and A*B>inc[0][1]**2:
            dup.add(inc[0][0])
    chans=[]
    for i,tr in enumerate(t):
        chans.extend([Triplet(tr.indices,tr.middle_mass/2)]*2 if i in dup else [tr])
    splits=[]
    for inc,(A,B,Ci) in zip(_incidence(p,chans),r):
        assert inc and sum(v for _,v in inc)==Ci
        j,q=zip(*[(j,abs(v)) for j,v in inc])
        H=sum(q)
        assert A*B>=H*H
        poly=None
        if A*B>H*H:
            assert len(j)>=2
            poly=(B,-(A*B+q[0]**2-(H-q[0])**2),A*q[0]**2)
        splits.append(Split(j,q,A,B,poly))
    assert len(chans)<=2*len(p)-2
    return Plan(p,high,tuple(chans),tuple(splits))


@dataclass(frozen=True)
class Cut:
    left_mass: F
    right_mass: F
    needed: F
    available_squared: F
    passes_necessary: bool


def quartic_zero_cut(poles,reps,h):
    """Necessary at a specified zero-potential pole for four-interior paths.

    Do not interpret success as global synthesis. Index h is 0-based.
    """
    p,r=_read(poles,reps)
    if not 0<=h<len(p):
        raise ValueError("cut index outside poles")
    C=[M[2] for M in r]
    if any(sum(c*x**k for c,x in zip(C,p)) for k in (0,1,2)):
        raise ValueError("first three cross moments must vanish")
    if sum(C[i]*(p[h]-p[i])**2 for i in range(h)):
        raise ValueError("the specified pole has nonzero squared potential")
    L,R=sum(C[:h],F(0)),sum(C[h+1:],F(0))
    A,B,_=r[h]
    return Cut(L,R,abs(L)+abs(R),A*B,L>=0 and R<=0 and A*B>=(abs(L)+abs(R))**2)
