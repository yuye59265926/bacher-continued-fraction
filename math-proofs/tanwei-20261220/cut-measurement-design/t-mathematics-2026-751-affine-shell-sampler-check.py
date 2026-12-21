"""#751 author replay, Python >=3.10, standard library.

Adjacent dependencies: t-tool-2026-affine-shell-sampler.py (A274),
and t-tool-2026-cut-shell-design.py (A273, only crossover check).
"""
from collections import Counter
from fractions import Fraction as F
from importlib.util import spec_from_file_location, module_from_spec
from itertools import combinations, permutations
from pathlib import Path
from random import Random
from sys import modules


def local(name,filename):
    if name in modules:
        return modules[name]
    spec=spec_from_file_location(name,Path(__file__).with_name(filename))
    m=module_from_spec(spec)
    modules[name]=m
    spec.loader.exec_module(m)
    return m


T=local("a274","t-tool-2026-affine-shell-sampler.py")
R=local("a273","t-tool-2026-cut-shell-design.py")


def planes(n):
    return tuple((a,b,c,a^b^c) for a,b,c in combinations(range(n),3)
                 if a^b^c>c)


def zero_one_product(S,ids):
    return 1-2*(sum(x in S for x in ids)%2)


def exact_plane_sum(S,P):
    return sum(zero_one_product(S,A) for A in P)


def independent_coefs(prefix,P):
    n=len(prefix)
    C=[0]*5
    for h in P:
        j=sum(x>=n for x in h)
        C[j]+=(-1)**sum(x<n and prefix[x]<0 for x in h)
    return tuple(C)


def all_affine_masks(n,neg):
    cnt=Counter()
    d=n.bit_length()-1
    for bs in permutations(range(1,n),d):
        image=[0]
        for b in bs:
            image += [x^b for x in image]
        if len(set(image))!=n:
            continue
        for u in range(n):
            mask=sum(1<<x for x in range(n) if image[x]^u in neg)
            cnt[mask]+=1
    return cnt


def sign_set(s):
    return {i for i,x in enumerate(s) if x<0}


def span_test():
    # Independent list of all affine maps, then full shell monomial moments.
    n=8
    P=planes(n)
    targets=tuple((J,sum(1<<j for j in J)) for r in range(5)
                  for J in combinations(range(n),r))
    for k in range(n+1):
        l=T.compile_shell(n,k)
        orbit_counts=[all_affine_masks(n,sign_set(s)) for s in l.templates]
        assert all(sum(cnt.values())==1344 for cnt in orbit_counts)
        uni=tuple(sum(1<<j for j in S) for S in combinations(range(n),k))
        for _,M in targets:
            y=lambda X:(-1)**((M&X).bit_count())
            D=sum(w*F(sum(c*y(X) for X,c in cnt.items()),1344)
                  for cnt,w in zip(orbit_counts,l.weights))
            assert D==F(sum(map(y,uni)),len(uni))
        for maximize in (False,True):
            trace=[]
            T._rebuild(n,k,maximize,trace)
            prefix=[]
            exp0=F(sum(exact_plane_sum({i for i in range(n) if M>>i&1},P)
                       for M in uni),len(uni))
            for s,C,exp in trace:
                prefix.append(s)
                assert C==independent_coefs(prefix,P)
                subset=sign_set(prefix)
                U=range(len(prefix),n)
                totals=[exact_plane_sum(subset|set(B),P)
                        for B in combinations(U,k-len(subset))]
                assert exp==F(sum(totals),len(totals))
                assert (exp>=exp0 if maximize else exp<=exp0)
                exp0=exp
    l=T.compile_shell(8,4)
    assert l.plane_sums==(-2,14) and l.weights==(F(4,5),F(1,5))
    Pcounts={exact_plane_sum(set(S),P) for S in combinations(range(8),4)}
    assert Pcounts=={-2,14}
    assert len(P)*T.shell_sign_moment(8,4,4)==F(6,5)
    return len(targets)*9


def larger_checks():
    rand=Random(1631)
    batches=((16,range(17)),(32,(4,8,13,14,16,17,28)),
             (64,(1,9,16,28,29,32,47,61,64)),(128,(0,58,59,63,64,128)))
    ns=0
    for n,ks in batches:
        P=planes(n)
        assert len(P)==n*(n-1)*(n-2)//24
        for k in ks:
            l=T.compile_shell(n,k)
            assert all(len(sign_set(s))==k for s in l.templates)
            vals=[exact_plane_sum(sign_set(s),P) for s in l.templates]
            assert tuple(vals)==l.plane_sums
            assert sum(w*d for w,d in zip(l.weights,vals))==len(P)*T.shell_sign_moment(n,k,4)
            draws=[l.sample(rand.getrandbits) for _ in range(12)]
            assert all(len(set(S))==len(S)==k and all(0<=i<n for i in S) for S in draws)
            ns+=1
    n=16
    d=R.optimal_design(n)
    assert d.shells==((7,F(4,25)),(6,F(21,25)))
    assert d.spectrum==(F(7623,250),F(63,250),F(63,250))
    laws=tuple(T.compile_shell(n,k) for k,w in d.shells)
    ws=tuple(w for k,w in d.shells)
    assert tuple(l.plane_sums for l in laws)==((-10,70),(-4,28))
    assert tuple(l.weights for l in laws)==((F(56,65),F(9,65)),(F(12,13),F(1,13)))
    want=R.expected_sign_moments(d)
    assert want==tuple(sum(w*T.shell_sign_moment(n,l.k,j) for w,l in zip(ws,laws))
                       for j in (2,4))
    # Each affine map independently over both 4-set types and the pair orbit.
    representative=((0,1),(0,1,2,3),(0,1,2,4))
    weighted=[F(0)]*3
    for l,w0 in zip(laws,ws):
        individual=[F(0)]*3
        for s,w1 in zip(l.templates,l.weights):
            counts=all_affine_masks(n,sign_set(s))
            assert sum(counts.values())==322560
            for j,J in enumerate(representative):
                M=sum(1<<x for x in J)
                individual[j]+=w1*F(sum(c*(-1)**((M&X).bit_count())
                                        for X,c in counts.items()),322560)
        assert tuple(individual)==tuple(T.shell_sign_moment(n,l.k,j) for j in (2,4,4))
        weighted=[x+w0*y for x,y in zip(weighted,individual)]
    assert tuple(weighted)==(want[0],want[1],want[1])
    mix=[T.sample_mixture(laws,ws,rand.getrandbits) for _ in range(100)]
    assert len({len(S) for S in mix})==2 and all(len(S)==len(set(S)) for S in mix)
    return ns,weighted


if __name__=="__main__":
    print("PASS: all n=8 affine laws, checks through degree four:",span_test())
    print("PASS: larger plane-sum/sampling shells, n=16 exact mixed moments:",larger_checks())
