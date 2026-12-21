"""Author replay #753, stdlib Python >=3.10.
Adjacent A276 t-tool-2026-finite-cut-budget.py.
A273 t-tool-2026-cut-shell-design.py is for the relaxed comparison only.
"""
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations
from math import isqrt
from pathlib import Path
from sys import modules


def local(name,f):
    if name in modules:
        return modules[name]
    spec=spec_from_file_location(name,Path(__file__).with_name(f))
    m=module_from_spec(spec)
    modules[name]=m
    spec.loader.exec_module(m)
    return m


T=local("a276","t-tool-2026-finite-cut-budget.py")
R=local("a273","t-tool-2026-cut-shell-design.py")


def gram_total(n,ds):
    e=tuple(combinations(range(n),2))
    vectors=[tuple((b>>i^b>>j)&1 for i,j in e) for b in ds]
    return tuple(tuple(sum(x*y for x,y in zip(U,V))
                       for V in zip(*vectors)) for U in zip(*vectors))


def differing_flags(ds,n):
    E=tuple(combinations(range(n),2))
    B=[0]+[sum(((S>>x^S>>y)&1)<<a for a,S in enumerate(ds)) for x,y in E]
    return {(a^b).bit_count() for a,b in combinations(B,2)}


def check():
    examples=[]
    for n in (4,16,64):
        allcuts=tuple(T.cut_masks(n,keep_empty=True))
        cuts=tuple(T.cut_masks(n))
        H=n*n//2
        assert len(allcuts)==H and len(set(allcuts))==H and allcuts.count(0)==1
        assert len(cuts)==H-1 and 0 not in cuts
        assert all(mask&1==0 for mask in allcuts)
        assert set(map(int.bit_count,allcuts))=={0,n//2,(n-isqrt(n))//2,(n+isqrt(n))//2}
        assert T.verify_even_moment(n,allcuts,F(0))
        assert T.verify_even_moment(n,cuts,F(-1,len(cuts)))
        assert differing_flags(cuts,n)=={H//2}
        if n<=16:
            G=gram_total(n,cuts)
            assert all(z==H//4*(1+int(i==j)) for i,row in enumerate(G) for j,z in enumerate(row))
            pad=tuple(T.repeat_masks(n,pad_mask=1))
            P=gram_total(n,pad)
            i0=tuple(combinations(range(n),2))
            a=[int(i==0 or j==0) for i,j in i0]
            assert all(z-G[i][j]==a[i]*a[j] for i,row in enumerate(P) for j,z in enumerate(row))
        bad=list(cuts)
        bad[0]=bad[1]
        assert not T.verify_even_moment(n,bad,F(-1,len(cuts)))
        K=n*(n-1)//2+1
        delta=H-1-K
        for t in range(1,3*n+5):
            assert T.repeat_budget(n,t)[-1]==(t*delta<2*K)
            assert T.repeat_budget(n,t,True)[-1]==(t*delta<K-1)
        a=T.repeat_budget(n)[1]
        b=T.repeat_budget(n,1,True)[1]
        V=R.optimal_design(n).value
        assert a>b and 0<=V-a<=F(n-2,2*n*(n-1)*(n*n-2))
        examples.append((n,H-1,a,b))
    assert examples[1]==(16,127,F(32,127),F(1,4))
    assert R.optimal_design(16).value-examples[1][2]==F(1,31750)
    return examples


def check_restriction():
    H=128
    results=[]
    for n in range(4,17):
        a=tuple(T.restricted_masks(16,n))
        N=len(a)
        assert T.verify_even_moment(n,a,F(N-H,N))
        B=T.restricted_budget(16,n)
        assert B[:2]==(N,F(H,4*N))
        if n>=9:
            assert N==127
        if n>=10:
            assert B[-1]
        results.append((n,N,B[-1]))
    return results


if __name__=="__main__":
    print("PASS exact finite caps, all even moments, 4/16 direct Gram:",check())
    print("PASS all truncations of the 16-label construction:",check_restriction())
