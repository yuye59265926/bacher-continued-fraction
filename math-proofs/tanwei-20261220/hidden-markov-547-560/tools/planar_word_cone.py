"""Exact finite-window sign audit for signed transfers of local dimension <=2.

Rows of a label-block A[a][b] act on message vectors from label b to a.
The weight of a0...ak is l[a0] A[a0][a1] ... A[a(k-1)][ak] z[ak].
Return a shortest negative word through the requested cap, or a finite-window
certificate. At most four directions per label are retained, including both
possible boundary rays. No conclusion beyond the cap. Python stdlib only.

    python planar_word_cone.py demo 10000 --max-length 100
    python planar_word_cone.py blocks data.json --max-length 100
    python planar_word_cone.py refresh model.json --max-length 100

JSON blocks: transfers, observers, terminals. Refresh: P, pi, labels, t.
Rational strings or integers. Labels are zero-based consecutive integers.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from math import gcd,lcm
import json


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def primitive(v):
    v=tuple(map(Q,v))
    d=lcm(*(x.denominator for x in v))
    u=tuple(int(d*x) for x in v)
    g=gcd(*u)
    return tuple(x//g for x in u) if g else u


def integer_matrix(A):
    d=lcm(*(x.denominator for row in A for x in row))
    M=tuple(tuple(int(d*x) for x in row) for row in A)
    g=gcd(*(x for row in M for x in row))
    return tuple(tuple(x//g for x in row) for row in M) if g else M


def reconstruct(chain):
    out=[]
    while chain is not None:
        a,chain=chain
        out.append(a)
    return tuple(out)


def cone_section(candidates,observer):
    """Return (negative witness chain, empty) or (None, up to 4 conic generators)."""
    lo=hi=None
    lo_s=hi_s=None
    boundary={}
    for v,w in candidates:
        p=dot(observer,v)
        if p<0:
            return w,()
        if not any(v):
            continue
        if len(v)==1:
            lo=hi=(v,w)
            continue
        q=observer[0]*v[1]-observer[1]*v[0]
        if not p:
            boundary[(q>0)-(q<0)]=(v,w)
        else:
            if lo_s is None or q*lo_s[1]<lo_s[0]*p:
                lo,lo_s=(v,w),(q,p)
            if hi_s is None or q*hi_s[1]>hi_s[0]*p:
                hi,hi_s=(v,w),(q,p)
    ans=list(boundary.values())
    if lo is not None:
        ans.append(lo)
    if hi is not None and hi!=lo:
        ans.append(hi)
    return None,tuple(ans)


def shortest_negative(transfers,observers,terminals,max_length):
    L=tuple(tuple(map(Q,x)) for x in observers)
    V=tuple(tuple(map(Q,x)) for x in terminals)
    T=tuple(tuple(tuple(tuple(map(Q,x)) for x in A) for A in row) for row in transfers)
    n=len(L)
    if not isinstance(max_length,int) or max_length<1:
        raise ValueError("need positive integer max_length")
    if not n or len(V)!=n or len(T)!=n or any(len(row)!=n for row in T):
        raise ValueError("block count mismatch")
    d=tuple(map(len,L))
    if any(s not in (1,2) for s in d) or any(not any(l) for l in L):
        raise ValueError("require local dimension 1 or 2 and nonzero observers")
    if any(len(v)!=s for v,s in zip(V,d)):
        raise ValueError("terminal shape mismatch")
    if any(len(A)!=d[a] or any(len(r)!=d[b] for r in A)
           for a,row in enumerate(T) for b,A in enumerate(row)):
        raise ValueError("transfer shape mismatch")
    LI=tuple(primitive(l) for l in L)
    TI=tuple(tuple(integer_matrix(A) for A in row) for row in T)
    old=()
    peak=0
    for length in range(1,max_length+1):
        new=[]
        for a in range(n):
            if length==1:
                choices=((primitive(V[a]),(a,None)),)
            else:
                choices=((tuple(dot(row,v) for row in TI[a][b]),(a,w))
                         for b,group in enumerate(old) for v,w in group)
            w,C=cone_section(choices,LI[a])
            if w is not None:
                word=reconstruct(w)
                value=weight(T,L,V,word)
                if value>=0:
                    raise ArithmeticError("negative certificate did not replay")
                return dict(word=word,length=length,weight=value,checked=length,budget=max_length,
                            nonnegative_through=length-1,peak_per_label=peak)
            new.append(C)
            peak=max(peak,len(C))
        old=tuple(new)
    return dict(word=None,length=None,weight=None,checked=max_length,
                nonnegative_through=max_length,peak_per_label=peak)


def weight(T,L,V,word):
    if not word:
        raise ValueError("empty word is not part of this model")
    v=V[word[-1]]
    for a,b in reversed(tuple(zip(word,word[1:]))):
        v=tuple(dot(row,v) for row in T[a][b])
    return dot(L[word[0]],v)


def refresh_blocks(P,pi,labels,t):
    P=tuple(tuple(map(Q,r)) for r in P)
    pi=tuple(map(Q,pi))
    labels=tuple(labels)
    n=len(pi)
    t=Q(t)
    if not n or len(P)!=n or len(labels)!=n or not 0<=t<1 or min(pi)<=0 or sum(pi)!=1:
        raise ValueError("bad state model")
    if any(len(row)!=n or min(row)<0 or sum(row)!=1 for row in P):
        raise ValueError("P must be stochastic")
    if any(sum(pi[i]*P[i][j] for i in range(n))!=pi[j] for j in range(n)):
        raise ValueError("P must have the supplied stationary law")
    k=len(set(labels))
    if set(labels)!=set(range(k)):
        raise ValueError("labels must be consecutive from zero")
    I=tuple(tuple(i for i,a in enumerate(labels) if a==b) for b in range(k))
    T=tuple(tuple(tuple(tuple(P[i][j]-t*pi[j] for j in J) for i in I0) for J in I) for I0 in I)
    L=tuple(tuple(pi[i] for i in I0) for I0 in I)
    V=tuple((Q(1),)*len(I0) for I0 in I)
    return T,L,V


def finite_bracket(P,pi,labels,max_length,bits=25):
    """Exact dyadic bracket for the finite-window de-refresh threshold."""
    if not isinstance(bits,int) or bits<1:
        raise ValueError("bits must be positive")
    lo,hi=Q(0),Q(1)
    for _ in range(bits):
        t=(lo+hi)/2
        X=shortest_negative(*refresh_blocks(P,pi,labels,t),max_length)
        if X["word"] is None:
            lo=t
        else:
            hi=t
    return lo,hi


def demo_model():
    pi=(Q(3,7),Q(1,14),Q(1,14),Q(3,7))
    t=(Q(1,10),Q(4,5),Q(1,5),Q(9,10))
    a=(0,0,1,1)
    p=((Q(2,5),Q(1,10)),(Q(1,10),Q(2,5)))
    R=tuple((1-x,x) for x in t)
    P=tuple(tuple(pi[y]*R[x][a[y]]*R[y][a[x]]/p[a[x]][a[y]] for y in range(4))
            for x in range(4))
    return P,pi,a


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("demo","blocks","refresh"))
    p.add_argument("input")
    p.add_argument("--max-length",type=int,default=100)
    p.add_argument("--bits",type=int)
    a=p.parse_args()
    try:
        if a.mode=="demo":
            P,pi,E=demo_model()
            t=Q(1,10)+Q(1,int(a.input))
        else:
            with open(a.input,encoding="utf-8") as fd:
                D=json.load(fd,parse_float=str)
            if a.mode=="refresh":
                P,pi,E,t=D["P"],D["pi"],D["labels"],D.get("t")
        if a.mode=="blocks":
            if a.bits is not None:
                raise ValueError("bisection applies only to de-refresh")
            X=shortest_negative(D["transfers"],D["observers"],D["terminals"],a.max_length)
        elif a.bits is not None:
            X=dict(interval=finite_bracket(P,pi,E,a.max_length,a.bits))
        else:
            X=shortest_negative(*refresh_blocks(P,pi,E,t),a.max_length)
        def encode(z):
            if isinstance(z,Q) and max(abs(z.numerator).bit_length(),z.denominator.bit_length())>12000:
                return dict(sign=(z>0)-(z<0),numerator_bits=abs(z.numerator).bit_length(),
                            denominator_bits=z.denominator.bit_length())
            return str(z)
        print(json.dumps(X,default=encode))
    except (ValueError,TypeError,KeyError,OSError,ZeroDivisionError) as e:
        p.error(str(e))


if __name__=="__main__":
    main()
