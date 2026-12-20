"""Author replay for #575. Run next to color_glue.py."""
from fractions import Fraction as F
from itertools import product
from color_glue import (glue,stationary_machine,word_probability,lag2_open,
                        renewal_jet,renewal_beta,renewal_source,cycle_excludes)


def part(n,activities):
    z=[F(1)]
    for j in range(1,n+1):
        z.append(z[-1]+sum(z[i]*activities.get((i,j),0) for i in range(j)))
    return z[-1]


def raw_word(w,mu,E,keep,C):
    out={}
    k=len(next(iter(E.values())))
    for j in range(1,len(w)):
        x=w[max(0,j-k):j]
        for d in range(1,len(x)+1):
            out[j-d,j]=keep**d*C(w[j-d:j+1])+E[x,w[j]][d-1]
    v=mu[w[0]] if w else 1
    for a in w[1:]:
        v*=F(1,2)
    return v*part(max(0,len(w)-1),out)


def check_nonlocal():
    k=3
    mu=(F(1,2),)*2
    open_machine=({0:F(1,2),1:F(1,2)},
                  {0:{0:F(5,8),1:F(3,8)},1:{0:F(3,8),1:F(5,8)}},{0:0,1:1})
    keep=F(2,3)
    E={(x,b):tuple((2*x[0]-1)*(2*b-1)*F(1,24*3**d) if d<=n else F(0)
                  for d in range(1,k+1))
       for n in range(1,k+1) for x in product(range(2),repeat=n) for b in range(2)}
    # e.g. a length-1 error with context length 3 can depend on older letters
    assert E[(0,1,1),1][0]!=E[(1,1,1),1][0]
    first=(F(1,3),F(2,3))
    M=glue(k,mu,open_machine,E,keep,first=first)
    A=lambda w: F((2*w[0]-1)*(2*w[-1]-1),4) if len(w)==2 else F(0)
    checked=0
    for n in range(8):
        for w in product(range(2),repeat=n):
            assert word_probability(M,w)==raw_word(w,first,E,keep,A)
            checked+=1
    print(checked,"nonlocal two-color initialized word identities")


def check_finite_base():
    eps,s,k=F(1,100),F(2,75),2
    keep=2*eps/s
    mu=(F(1,2),)*2
    E={}
    for n in (1,2):
        for x in product(range(2),repeat=n):
            for b in range(2):
                a=(2*x[0]-1)*(2*b-1)
                E[x,b]=(a*eps**2/s,
                        a*((1-s)*eps**2/s**2-keep**2/4)) if n==2 else (F(0),F(0))
    base=lag2_open()
    M=glue(k,mu,base,E,keep)
    stat=stationary_machine(M,k)
    pi,rows,labels=stat
    assert len(pi)<=4*(len(base[0])+k)
    for j,v in pi.items():
        assert sum(pi[i]*row.get(j,0) for i,row in rows.items())==v
    check=0
    for n in range(8):
        for w in product(range(2),repeat=n):
            z=F(1,2**n)
            for a,b in zip(w,w[2:]):
                z*=1+eps**2*(2*a-1)*(2*b-1)
            assert word_probability(stat,w,1-s)==z
            assert word_probability(M,w)==word_probability(stat,w)
            check+=2
    print(check,"stationary residual and true refreshed word identities;",
          len(base[0]),"base states;",len(stat[0]),"compiled recurrent states")


def q_renewal(mu,C,w):
    v=F(1)
    for a in w:
        v*=mu[a]
    return v*part(max(0,len(w)-1),
                  {(i,j):renewal_beta(mu,C,w[i:j+1]) for j in range(1,len(w))
                   for i in range(max(0,j-len(C)),j)})


def check_infinite_base():
    total,fcount=0,0
    for k in (4,5,6,7):
        mu,C=renewal_jet(k)
        den=(F(1),-(1+C[0]))+tuple(-x for x in C[1:])
        # Rational complex arithmetic for D(zeta)=0.
        def mul(p,q):
            a,b=p
            c,d=q
            return a*c-b*d,a*d+b*c
        q=(F(-3,5),F(4,5))
        z=(F(0),F(0))
        for a in reversed(den):
            z=mul(z,q)
            z=z[0]+a,z[1]
        assert z==(0,0)
        T=renewal_source(k,F(1,100))
        assert T[(0,)*k]!=T[(1,)+(0,)*(k-1)]
        v=[F(1)]
        for n in range(1,65):
            v.append(-sum(den[d]*v[n-d] for d in range(1,min(k,n)+1)))
        assert all(F(1,4)<y<2**(k-2) for y in v)
        fcount+=len(v)
        for n in range(7):
            for w in product(range(2),repeat=n):
                z=q_renewal(mu,C,w)
                assert z>0
                for i,a in enumerate(w):
                    if a==1:
                        assert z*mu[1]==q_renewal(mu,C,w[:i+1])*q_renewal(mu,C,w[i:])
                assert sum(q_renewal(mu,C,(a,)+w) for a in range(2))==z
                assert sum(q_renewal(mu,C,w+(a,)) for a in range(2))==z
                total+=1
    for n in (1,3,7,12):
        z=F(1,144*n*5**(2*n))
        assert cycle_excludes(F(-3,5),F(4,5),z/2,n)
        assert not cycle_excludes(F(-3,5),F(4,5),z,n)
    print(total,"positive renewal words with marker factorization and marginals;",
          fcount,"renewal coefficients; 4 exact phase-distance controls")


if __name__=="__main__":
    check_nonlocal()
    check_finite_base()
    check_infinite_base()
