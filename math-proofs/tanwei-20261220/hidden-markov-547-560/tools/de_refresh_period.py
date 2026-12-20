"""Exact observed-word de-refresh and a binary periodic obstruction certificate.

Strip a stationary refresh t using cut inclusion-exclusion on word probabilities.
A negative value rules out any stationary HMM with P >= t * 1*pi, whether or
not reversible. The specialized period checker accepts a four-state binary
reversible model with all block minima simultaneously at a certified given
t0 and computes its transverse discriminant and exact negative-word search.

    python de_refresh_period.py demo 100
    python de_refresh_period.py word input.json
    python de_refresh_period.py period input.json

JSON word: probabilities [[word,p], ...], word [symbols], t.
JSON period: P, pi, labels, t0, optional t and max_k (default 10000).
Demo integer N gives t=1/10+1/N. Rational entries as strings or integers.
Absence of a found negative term in max_k iterations is NOT a certificate.
Python standard library only.
"""
from fractions import Fraction as Q
from argparse import ArgumentParser
from math import lcm
import json


def de_refresh(p,word,t,normalize=True):
    """Signed word weight from p alone. Input p exact, covers all subwords."""
    w,t=tuple(word),Q(t)
    if not 0<=t<1:
        raise ValueError("need 0 <= t < 1")
    if not w:
        return Q(1)
    g=[Q(1)]
    for i in range(1,len(w)+1):
        g.append(Q(p(w[:i]))-t*sum(g[j]*Q(p(w[j:i])) for j in range(1,i)))
    return g[-1]/(1-t)**(len(w)-1) if normalize else g[-1]


def mm(A,B):
    return tuple(tuple(sum(x*y for x,y in zip(a,b)) for b in zip(*B)) for a in A)


def diff(A,B):
    return tuple(tuple(a-b for a,b in zip(x,y)) for x,y in zip(A,B))


def plus(A,B):
    return tuple(tuple(a+b for a,b in zip(x,y)) for x,y in zip(A,B))


def scalar(c,A):
    return tuple(tuple(c*x for x in a) for a in A)


def trace_disc(B):
    return (B[0][0]-B[1][1])**2+4*B[0][1]*B[1][0]


def block_data(P,pi,labels,t0):
    """Build signed link blocks in the two label-state orders tracking the forced cycle."""
    P=tuple(tuple(map(Q,row)) for row in P)
    pi=tuple(map(Q,pi))
    labels=tuple(labels)
    t0=Q(t0)
    if len(pi)!=4 or len(P)!=4 or len(labels)!=4 or labels.count(0)!=2 or labels.count(1)!=2:
        raise ValueError("need four states, two with each binary label")
    if not 0<t0<1 or sum(pi)!=1 or min(pi)<=0 or any(len(row)!=4 or min(row)<0 or sum(row)!=1 for row in P):
        raise ValueError("invalid stationary input or boundary")
    if any(pi[i]*P[i][j]!=pi[j]*P[j][i] for i in range(4) for j in range(i)):
        raise ValueError("ordinary detailed balance fails")
    A=tuple(sorted((i for i,a in enumerate(labels) if a==0),
                   key=lambda x:sum(v for v,a in zip(P[x],labels) if a==1)))
    B=tuple(sorted((i for i,a in enumerate(labels) if a==1),
                   key=lambda x:sum(v for v,a in zip(P[x],labels) if a==1)))
    L0,H0=A
    L1,H1=B
    groups=((H0,L0),(L0,H0),(L1,H1),(H1,L1),(H0,L0))
    base=tuple(tuple(tuple(P[i][j]-t0*pi[j] for j in J) for i in I)
               for I,J in zip(groups,groups[1:]))
    if any(A[0][1]!=0 or min(A[0][0],A[1][0],A[1][1])<=0 for A in base):
        raise ValueError("model does not have the saturated forced cycle")
    d=tuple((tuple(-pi[j] for j in J),)*2 for J in groups[1:])
    z=((Q(1),Q(0)),(Q(0),Q(1)))
    dz=((Q(0),Q(0)),)*2
    for B,dB in zip(base,d):
        dz=plus(mm(dz,B),mm(z,dB))
        z=mm(z,B)
    if z[0][0]!=z[1][1] or not z[1][0]>0 or not dz[0][1]<0:
        raise ArithmeticError("forced-cycle derivative invariants failed")
    return dict(alpha0=t0,period0=z,derivative=dz,discriminant0=trace_disc(z),
                discriminant_derivative=4*z[1][0]*dz[0][1],
                blocks0=base,block_derivatives=d,start=tuple(pi[i] for i in groups[0]))


def shifted_period(B,t):
    delta=Q(t)-B["alpha0"]
    z=((Q(1),Q(0)),(Q(0),Q(1)))
    for M,dM in zip(B["blocks0"],B["block_derivatives"]):
        z=mm(z,plus(M,scalar(delta,dM)))
    return z


def periodic_witness(B,t,max_k=10000):
    t=Q(t)
    if not 0<=t<1 or max_k<0:
        raise ValueError("invalid refresh or search cap")
    C=shifted_period(B,t)
    den=lcm(*(x.denominator for a in C for x in a))
    A=tuple(tuple(int(den*x) for x in a) for a in C)
    start_den=lcm(*(x.denominator for x in B["start"]))
    x,y=(int(start_den*w) for w in B["start"])
    for k in range(max_k+1):
        if x+y<0:
            return dict(k=k,length=4*k+1,word="0"+"0110"*k,
                        unnormalized=Q(x+y,start_den*den**k),discriminant=trace_disc(C))
        x,y=x*A[0][0]+y*A[1][0],x*A[0][1]+y*A[1][1]
    return dict(k=None,length=None,discriminant=trace_disc(C))


def demo_model():
    pi=(Q(3,7),Q(1,14),Q(1,14),Q(3,7))
    t=(Q(1,10),Q(4,5),Q(1,5),Q(9,10))
    a=(0,0,1,1)
    p=((Q(2,5),Q(1,10)),(Q(1,10),Q(2,5)))
    R=tuple((1-x,x) for x in t)
    P=tuple(tuple(pi[y]*R[x][a[y]]*R[y][a[x]]/p[a[x]][a[y]] for y in range(4))
            for x in range(4))
    return P,pi,a,Q(1,10)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=("demo","word","period"))
    p.add_argument("item")
    a=p.parse_args()
    try:
        if a.mode=="demo":
            P,pi,labels,t0=demo_model()
            B=block_data(P,pi,labels,t0)
            out=dict(alpha0=t0,discriminant_derivative=B["discriminant_derivative"],
                     witness=periodic_witness(B,t0+Q(1,int(a.item))))
        else:
            with open(a.item,encoding="utf-8") as fd:
                D=json.load(fd,parse_float=str)
            if a.mode=="word":
                table={tuple(w):Q(q) for w,q in D["probabilities"]}
                out=dict(weight=de_refresh(table.__getitem__,D["word"],D["t"]))
            else:
                out=block_data(D["P"],D["pi"],D["labels"],D["t0"])
                if "t" in D:
                    out["witness"]=periodic_witness(out,D["t"],D.get("max_k",10000))
        def encode(z):
            if isinstance(z,Q) and max(abs(z.numerator).bit_length(),z.denominator.bit_length())>12000:
                return {"sign":(z>0)-(z<0),"numerator_bits":abs(z.numerator).bit_length(),
                        "denominator_bits":z.denominator.bit_length()}
            return str(z)
        print(json.dumps(out,default=encode))
    except (ValueError,KeyError,OSError,ZeroDivisionError) as e:
        p.error(str(e))


if __name__=="__main__":
    main()
