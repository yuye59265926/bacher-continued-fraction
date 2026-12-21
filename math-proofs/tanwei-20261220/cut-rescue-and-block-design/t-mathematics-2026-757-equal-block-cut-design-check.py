"""Author replay #757. Adjacent t-tool-2026-equal-block-cut-design.py."""
from collections import defaultdict
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations, product, permutations
from math import comb
from pathlib import Path
from random import Random
from sys import modules

if "a280" in modules:
    T=modules["a280"]
else:
    spec=spec_from_file_location("a280",Path(__file__).with_name("t-tool-2026-equal-block-cut-design.py"))
    T=module_from_spec(spec)
    modules["a280"]=T
    spec.loader.exec_module(T)


def extrema():
    cnt=0
    for h in range(2,5):
        for L in range(2,8):
            for t in range(6):
                m=h*L+t
                for mode in ('theta','cactus') if L>=3 else ('theta',):
                    A=defaultdict(set)
                    for r,C in T.macro_types(h,L,t,mode):
                        A[r,sum(C),C[0]%2].add(sum(x*x for x in C))
                    B=defaultdict(set)
                    for C in product(range(L+1),repeat=h):
                        p={x%2 for x in C}
                        if len(p)!=1 or (mode=='cactus' and p!={0}):
                            continue
                        for r in {m//2,(m+1)//2}:
                            if 0<=r-sum(C)<=t:
                                B[r,sum(C),C[0]%2].add(sum(x*x for x in C))
                    assert dict(A)=={i:{min(x),max(x)} for i,x in B.items()}
                    cnt+=1
    return cnt


def all_closed():
    n=0
    for h in range(2,11):
        for L in range(2,14):
            for mode in ('theta','cactus') if L>=3 else ('theta',):
                q,d=T.solve(h,L,0,mode,certificate=True)
                assert (q is not None)==T.bridge_free(h,L,mode)
                if q is None:
                    assert T.verify_no(h,L,0,mode,d)
                else:
                    assert len(q)<=5 and T.verify(h,L,0,mode,q)
                n+=1
    return n


def graph(h,L,t,mode):
    E=[]
    count=2 if mode=='theta' else 1
    for _ in range(h):
        seq=(0,)+tuple(range(count,count+L-1))+(1 if mode=='theta' else 0,)
        E.extend(zip(seq,seq[1:]))
        count+=L-1
    if t:
        seq=(0,)+tuple(range(count,count+t))
        E.extend(zip(seq,seq[1:]))
        count+=t
    return count,tuple(E)


def actual(h,L,t,mode):
    law=T.solve(h,L,t,mode)
    assert law is not None
    n,E=graph(h,L,t,mode)
    legal={frozenset(i for i,(a,b) in enumerate(E) if (S>>a^S>>b)&1)
           for S in range(1<<(n-1))}
    X=defaultdict(F)
    for r,C,p in law:
        Cset=set(permutations(C))
        for cs in Cset:
            options=[tuple(combinations(range(i*L,(i+1)*L),b)) for i,b in enumerate(cs)]
            options.append(tuple(combinations(range(h*L,h*L+t),r-sum(C))))
            nout=1
            for V in options:
                nout*=len(V)
            for z in product(*options):
                D=frozenset(j for a in z for j in a)
                assert D in legal
                X[D]+=p/(len(Cset)*nout)
    m=len(E)
    assert sum(X.values())==1
    diag=sum(F(len(D),m)*w for D,w in X.items())
    diff=F((m//2)*((m+1)//2),m*(m-1))
    for i in range(m):
        for j in range(i,m):
            assert sum(w for D,w in X.items() if i in D and j in D)==(
                diag if i==j else diag-diff)
    assert all(frozenset(T.sample_edges(h,L,t,mode,law,Random(j))) in legal
               for j in range(25))
    return len(X)


def controls():
    q,d=T.solve(2,6,0,'cactus',certificate=True)
    assert q is None and T.verify_no(2,6,0,'cactus',d)
    assert T.solve(2,6,0,'theta')
    assert T.solve(3,3,0,'theta') is None
    assert T.solve(3,4,2,'cactus') is None
    assert T.solve(3,4,2,'theta')
    q=T.solve(4,2,0,'theta')
    assert {C[0]%2 for r,C,p in q if p}=={0,1}
    assert not T.verify(4,2,0,'theta',((4,(1,1,1,1),F(1)),))
    return len(q)


if __name__=="__main__":
    print("PASS macro extrema against all small integer counts:",extrema())
    print("PASS exact rational solver vs closed no-bridge classes:",all_closed())
    X=((2,2,0,'theta'),(2,6,0,'theta'),(5,3,0,'theta'),(3,4,2,'theta'),(2,4,3,'cactus'))
    print("PASS real graph cut Gram checks:",[(s,actual(*s)) for s in X])
    print("PASS non-composable parity and restricted controls:",controls())
