"""Author replay #903; exact edge signs and a float-only local smoke check."""
from fractions import Fraction as Q
from math import cosh, log, log2
from pathlib import Path
from random import Random
import runpy

A=runpy.run_path(str(Path(__file__).with_name(
    "t-tool-2026-constant-edge-power-certificate.py")))
C=A["certificate"]


def dense(E,z,q):
    G={}
    for u,v,w in E:
        G.setdefault(u,[]).append((v,w));G.setdefault(v,[]).append((u,w))
    lo=hi=Q(0)
    for a,x in z.items():
        todo=[(a,None,Q(0))]
        while todo:
            u,p,d=todo.pop()
            if u in z:
                b,c=A["pow_interval"](d,q,48)
                w=x*z[u]
                lo+=min(w*b,w*c);hi+=max(w*b,w*c)
            todo.extend((v,u,d+w) for v,w in G[u] if v!=p)
    return lo,hi


def general():
    rng=Random(903426)
    npos=0; hsum=0
    for _ in range(160):
        n=rng.randrange(4,19)
        E=[(i,rng.randrange(i),Q(rng.randrange(1,11),rng.randrange(1,8)))
           for i in range(1,n)]
        M=rng.sample(range(n),rng.randrange(4,n+1))
        z={i:Q(rng.randrange(-4,5),rng.randrange(1,8)) for i in M}
        z[M[0]]=-sum(z[i] for i in M[1:])
        if not any(z.values()): z[M[0]],z[M[1]]=Q(1),Q(-1)
        q=1+Q(1,2*(n-2))
        f=C(E,M,q,charge=z,bits=48); g=C(E,M,q,bits=48)
        npos+=f["retained_pairs"];hsum+=f["unmarked_branches"]
        assert f["strict_sufficient"] and g["strict_sufficient"]
        assert len(f["ordered_edges"])==len(M)+f["unmarked_branches"]-1
        assert 0<=f["unmarked_branches"]<=len(M)-2
        a,b=f["direct"];c,d=dense(E,z,q)
        assert max(a,c)<=min(b,d) and b<0
    return npos,hsum


def controls():
    q=Q(8,5); m=("r",0,1,2)
    z={"r":-1,0:Q(1,3),1:Q(1,3),2:Q(1,3)}
    E=[("r",i,Q(1)) for i in range(3)]
    bad=C(E,m,q,charge=z)
    assert bad["direct"][0]>0 and not bad["strict_sufficient"]
    E=[("r",i,Q(4**i)) for i in range(3)]
    f=C(E,m,q)
    assert f["strict_sufficient"] and f["row_upper"]<Q(971,1000)
    E=[((i-1)//2,i,Q(3,2) if i==7 else Q(1)) for i in range(1,15)]
    f=C(E,range(7,15),Q(7,6))
    assert f["unmarked_branches"]==6 and f["row_upper"]<Q(997,1000)
    E=[(0,1,Q(1)),(1,2,Q(2)),(1,3,Q(3)),(3,4,Q(1)),(3,5,Q(2))]
    G,M=A["skeleton"](E,(0,2,4))
    assert set(G)=={0,1,2,4} and G[1][4]==4 and G[0][1]==1
    for q in (Q(4,3),Q(3,2),Q(8,5)):
        a,b=A["pair_interval"](1,1,0,q,50)
        c,d=A["pow_interval"](Q(2),q-1,50)
        assert max(a,c-1)<=min(b,d-1)
        c,d=A["pair_interval"](1,1,1,q,50)
        e,f=A["pair_interval"](1,3,0,q,50)
        assert d<a and f<a


def local_float_only():
    # Reversing the sign of all log arm lengths leaves the kernel unchanged.
    q0=log2(3); n=3
    coef=q0*(q0-2**(q0-1))/(4*(n-1)*2**(q0-1)*log(2))
    for t in (.02,.01,.005):
        za=(-t,0,t)
        def leading(q):
            K=[[0.0 if i==j else
                2**(q-1)*cosh((za[i]-za[j])/2)**q-cosh(q*(za[i]-za[j])/2)
                for j in range(n)] for i in range(n)]
            y=[1.0]*n
            for _ in range(72):
                x=[sum(a*b for a,b in zip(row,y)) for row in K]
                z=sum(x)
                y=[a/z for a in x]
            return z
        a,b=q0,1.7
        for _ in range(45):
            q=(a+b)/2
            if leading(q)>1:b=q
            else:a=q
        assert abs(((a+b)/2-q0)/(coef*2*t*t)-1)<.002


def main():
    p,h=general();controls();local_float_only()
    print("PASS #903: 160 exact sparse/dense controls,",p,"signed positive edge pairs;",
          h,"unmarked branch occurrences; three interval pairs,",
          "two analytic-bound improvements, exact star failure,",
          "three labeled float-only local checks.")


if __name__=="__main__":
    main()
