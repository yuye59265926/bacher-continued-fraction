"""Author replay #750 / A273."""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from random import Random
import importlib.util
import sys

NAME="cut_shell_design"
if NAME not in sys.modules:
    spec=importlib.util.spec_from_file_location(NAME,Path(__file__).with_name("t-tool-2026-cut-shell-design.py"))
    m=importlib.util.module_from_spec(spec)
    sys.modules[NAME]=m
    spec.loader.exec_module(m)
from cut_shell_design import (modes,optimal_design,components,moment_certificate,
    recover,invert_gram,balanced_repair)


def cut(S,w,edges):
    return sum(x for x,(i,j) in zip(w,edges) if (i in S)!=(j in S))


def rank(M):
    M=[list(map(F,row)) for row in M]
    r=0
    for j in range(len(M[0])):
        p=next((i for i in range(r,len(M)) if M[i][j]),None)
        if p is None:
            continue
        M[p],M[r]=M[r],M[p]
        x=M[r][j]
        M[r]=[v/x for v in M[r]]
        for i in range(r+1,len(M)):
            x=M[i][j]
            M[i]=[u-x*v for u,v in zip(M[i],M[r])]
        r+=1
    return r


def mixture_brute(n,K):
    s=[modes(n,k) for k in K]
    ans=max(min(x) for x in s)
    for x,y in combinations(s,2):
        for i,j in combinations(range(3),2):
            a=x[i]-x[j]
            b=y[i]-y[j]
            if a!=b:
                p=b/(b-a)
                if 0<=p<=1:
                    ans=max(ans,min(p*u+(1-p)*v for u,v in zip(x,y)))
    return ans


def run():
    a=optimal_design(4)
    assert a.value==F(2,7) and dict(a.shells)=={2:F(3,7),1:F(4,7)}
    assert optimal_design(6).value==F(4,15)
    assert optimal_design(6).shells==((2,F(1)),)

    rng=Random(750)
    for n in range(4,10):
        edges=tuple(combinations(range(n),2))
        w=tuple(F(rng.randint(-10,10),3) for _ in edges)
        spl=components(n,w)
        for k in range(1,n//2+1):
            S=list(map(set,combinations(range(n),k)))
            expected=tuple(sum(cut(s,u,edges)*cut(s,v,edges) for s in S)/len(S)
                           for u,v in combinations(spl,2))
            assert not any(expected)
            actual=tuple(sum(cut(s,v,edges)**2 for s in S)/len(S) for v in spl)
            assert actual==tuple(z*sum(x*x for x in v) for z,v in zip(modes(n,k),spl))
        d=optimal_design(n)
        dist=[]
        for k,p in d.shells:
            ss=tuple(combinations(range(n),k))
            dist.extend((s,p/len(ss)) for s in ss)
        assert moment_certificate(d,dist)
        assert recover(d,[(s,p,cut(s,w,edges)) for s,p in dist])==w
        assert moment_certificate(d,[((set(range(n))-set(s)),p) for s,p in dist])
        assert not moment_certificate(d,[(dist[0][0],1)])

    for n in range(4,13):
        allsizes=tuple(range(1,n//2+1))
        for p in product((0,1),repeat=len(allsizes)):
            K=[v for v,u in zip(allsizes,p) if u]
            if not K:
                continue
            d=optimal_design(n,K)
            assert d.value==mixture_brute(n,K)==min(d.spectrum)
            for k in K:
                _,b,c=modes(n,k)
                g=d.weight_additive
                assert g*b+(1-g)*c<=d.value
        if n%2==0:
            E=tuple(combinations(range(n),2))
            def row(S):
                return [int((i in S)!=(j in S)) for i,j in E]
            half=[row(S) for S in combinations(range(n),n//2)]
            assert rank(half)==len(E)-(n-1)
            extra=balanced_repair(n)
            assert len(extra)==n-1
            assert rank(half+[row(S) for S in extra])==len(E)

    for n in range(4,100):
        d=optimal_design(n)
        if len(d.shells)==2:
            l,r=sorted((n-2*k)**2 for k,p in d.shells)
            z=n-2
            loss=F((z-l)*(r-z),4*n*(n-1)*(n*n+z-l-r))
            assert F(1,4)+F(1,2*n*(n-1))-d.value==loss
        else:
            assert d.value==F(1,4)+F(1,2*n*(n-1))

if __name__=="__main__":
    run()
    print("#750 / A273: direct shell Gram spectra and recovery, all size subsets")
    print("through n=12, exact balanced repair, and deficit identity passed.")
