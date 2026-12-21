"""A305 author replay: independent basis/matching and transfer checks."""
from fractions import Fraction as F
from itertools import combinations
from math import prod,cos,pi
from pathlib import Path
import random
import runpy

if "basis_certificate" not in globals():
    api=runpy.run_path(str(Path(__file__).with_name(
        "t-tool-2026-matroid-fibre-tree-curvature.py")))
    for k in ("basis_certificate","tree_covariance","tree_currents","ladder","dot"):
        globals()[k]=api[k]


def trees(n,E):
    for t in combinations(range(len(E)),n-1):
        cc=[{i} for i in range(n)]
        for q in t:
            i,j=E[q]
            if cc[i] is cc[j]:
                break
            c=cc[i]|cc[j]
            for k in c:
                cc[k]=c
        else:
            yield frozenset(t)


def brute_cov(n,E,w):
    Bs=list(trees(n,E))
    W=[prod(w[i] for i in B) for B in Bs]
    Z=sum(W)
    p=tuple(F(sum(a for B,a in zip(Bs,W) if i in B),Z) for i in range(len(E)))
    return p,tuple(tuple(F(sum(a for B,a in zip(Bs,W) if i in B and j in B),Z)
                         -p[i]*p[j] for j in range(len(E)))
                   for i in range(len(E)))


def block_var(w,S,a,up):
    # Independent via ordered exchange flow, not fiber grouping.
    m=len(w)
    mass={B:prod(w[i] for i in B) for B in S}
    norm=(m-len(S[0]) if up else len(S[0]))*sum(mass.values())
    if not norm:
        return F(0)
    v=F(0); Seq=set(S)
    for B,C in combinations(S,2):
        if len(B^C)==2:
            J=B|C if up else B&C
            if up:
                W=sum(mass[J-{i}] for i in J if J-{i} in Seq)
            else:
                W=sum(mass[J|{i}] for i in range(m) if i not in J and J|{i} in Seq)
            v+=mass[B]*mass[C]*sum(a[i]-a[j] for i in B-C for j in C-B)**2/W
    return v/norm


def independent_binary(M):
    p={}
    for w in M:
        while w:
            j=w.bit_length()-1
            if j not in p:
                p[j]=w;break
            w^=p[j]
        else:
            return False
    return True


def quad(C,a):
    return sum(x*dot(r,a) for x,r in zip(a,C))


def main():
    rng=random.Random(782)
    fano=tuple(frozenset(t) for t in combinations(range(7),3)
               if independent_binary([i+1 for i in t]))
    matroids=[]
    for m,r in ((5,1),(6,2),(7,4),(8,7)):
        matroids.append((m,tuple(frozenset(t) for t in combinations(range(m),r))))
    matroids.extend(((7,fano),(9,tuple(B|{j} for B in fano for j in (7,8))),
                     (6,tuple(trees(4,tuple(combinations(range(4),2)))))))
    for m,Bs in matroids:
        for q in range(4):
            w=[F(rng.randint(1,6),rng.randint(1,3)) for i in range(m)]
            a=[F(rng.randint(-9,9),3) for i in range(m)]
            res=basis_certificate(w,Bs,a)
            assert res["variance"]>=max(res["up"],res["down"],res["directional_floor"])
            assert all(res[k]==block_var(w,Bs,a,up)
                       for k,up in (("up",True),("down",False)))
            arbitrary={B:rng.randint(1,13) for B in Bs}
            ar=basis_certificate([1]*m,Bs,a,base_masses=arbitrary)
            assert ar["variance"]>=max(ar["directional_floor"],ar["up"],ar["down"])
    try:
        basis_certificate([1]*4,[{0,1},{2,3}],[1,1,-1,-1])
    except ValueError:
        pass
    else:
        raise AssertionError("fixed-size matchings not generally a matroid")

    for circ,n in ((False,3),(False,4),(True,3),(True,4),(True,6)):
        E=ladder(n,circ);w=[rng.choice([F(1,2),F(1),F(2)]) for _ in E]
        assert tree_covariance(2*n,E,w)==brute_cov(2*n,E,w)
    for circ in (False,True):
        for n in (4,6,10,16,24,40):
            E=ladder(n,circ)
            q=n if circ else n-1
            pos=tuple(range(q))*2+tuple(range(n))
            J=tree_currents(2*n,E)
            p=tuple(J[i][i] for i in range(len(E)))
            C=tuple(tuple(p[i]*(1-p[i]) if i==j else -x*x
                          for j,x in enumerate(row)) for i,row in enumerate(J))
            # Low-cost transfer-entry checks via the pointwise Green bounds.
            for i in range(n-1):
                assert abs(J[2*q+i][2*q+i+1])>=F(1,8)
            for i in range(q):
                assert abs(J[i][2*q+i])>=F(1,8)
                assert abs(J[q+i][2*q+i])>=F(1,8)
            for i,j in combinations(range(q),2):
                if circ:
                    assert max(J[i][j]**2,J[i][q+j]**2)>=F(1,4*n*n)
                else:
                    assert abs(J[i][j])<=F(2,2**abs(pos[i]-pos[j]))
            if circ:
                f=tuple(cos(2*pi*i/n) for i in pos)
                assert quad(C,f)/dot(f,f)<50/n
            else:
                avg=F(sum(pos),len(pos))
                f=tuple(F(i)-avg for i in pos)
                assert quad(C,f)/dot(f,f)<200/(n*n)
    print("PASS: 28 product and 28 arbitrary matroid laws, 56 independent "
          "fiber-flow checks, true spanning-tree enumeration in 5 ladders, "
          "12 transfer/curvature controls; nonmatroid family rejected.")

if __name__=="__main__":
    main()
