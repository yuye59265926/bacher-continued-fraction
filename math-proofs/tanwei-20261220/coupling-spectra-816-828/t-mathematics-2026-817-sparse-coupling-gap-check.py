#!/usr/bin/env python3
"""Author checks for sparse coupling spectral gaps, exact unless noted."""
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement
from math import sin,pi
from pathlib import Path
from random import Random
from runpy import run_path

T=run_path(str(Path(__file__).with_name("t-tool-2026-sparse-coupling-gap.py")))
unpack, form, branch, tree = [T[k] for k in
    ("unpack","gap_form","branch_certificate","tree_cap")]
pair, cycle, pad, gen, build = [T[k] for k in
    ("sharp_pair","balanced_cycle","even_three_partition","sharpness_instance","star_from_groups")]
rng=Random(817340)


def gap_cmp(P,t):
    """Compare the true gap to t: +1 strictly higher, 0 equal, -1 lower.
    Form a basis for the centered subspace; exact Schur reduction.
    """
    P,p,q=unpack(P)
    m,n=len(p),len(q)
    H=[[(1-t)*(p[i] if i==j else 0)
        -sum(P[i][k]*P[j][k]/q[k] for k in range(n))
        for j in range(m)] for i in range(m)]
    S=[[H[i][j]-p[j]*H[i][-1]/p[-1]-p[i]*H[-1][j]/p[-1]
        +p[i]*p[j]*H[-1][-1]/(p[-1]*p[-1])
        for j in range(m-1)] for i in range(m-1)]
    zero=False
    for i in range(m-1):
        z=S[i][i]
        if z<0:
            return -1
        if not z:
            if any(S[i][j] for j in range(i+1,m-1)):
                return -1
            zero=True
        else:
            for a in range(i+1,m-1):
                for b in range(i+1,m-1):
                    S[a][b]-=S[a][i]*S[i][b]/z
    return 0 if zero else 1


def randtree(m,n):
    E={(0,0)}
    A,B=[0],[0]
    V=[(0,i) for i in range(1,m)]+[(1,j) for j in range(1,n)]
    rng.shuffle(V)
    for side,x in V:
        if side:
            E.add((rng.choice(A),x))
            B.append(x)
        else:
            E.add((x,rng.choice(B)))
            A.append(x)
    P=[]
    for i in range(m):
        a=[rng.randint(1,19) if (i,j) in E else 0 for j in range(n)]
        P.append([Q(x,m*sum(a)) for x in a])
    return P


tr=0
for _ in range(340):
    m,n=rng.randint(2,8),rng.randint(1,9)
    P=randtree(m,n)
    R=tree(P)
    assert gap_cmp(P,Q(0))==1
    assert gap_cmp(P,R["universal"])==(0 if R["equality"] else -1)
    assert gap_cmp(P,R["upper"])<=0
    if R["witness"] is not None:
        assert form(P,R["witness"])==R["upper"]
    tr+=1

sharp=0
for m in range(5,12):
    for den in [1,2,3,4,7,11]:
        C=Q(2,m*(m-1)*den)
        A,B=pair(m,C)
        _,p,q=unpack(A)
        assert unpack(B)[1:]==(p,q)
        assert max(q)==C
        assert sum(x>0 for a in A for x in a)==m+len(q)-1
        assert sum(x>0 for a in B for x in a)==m+len(q)-1
        assert gap_cmp(A,C)==0 and gap_cmp(B,m*C/4)==0
        assert not tree(A)["equality"] and tree(B)["equality"]
        sharp+=1


def separator_example(m,groups,S):
    # General cyclic support with several removed rows and nonuniform p.
    E=[]
    for A in groups:
        for j in range(rng.randint(2,4)):
            E.append(set(A)|set(S))
    M=[[rng.randint(1,12) if i in e else 0 for e in E] for i in range(m)]
    d=sum(map(sum,M))
    return [[Q(x,d) for x in a] for a in M]


sep=0
for _ in range(170):
    m=rng.randint(4,9)
    s=rng.randint(0,m-3)
    S=tuple(range(s))
    k=rng.randint(s+1,m-1)
    H=(tuple(range(s,k)),tuple(range(k,m)))
    P=separator_example(m,H,S)
    R=branch(P,S)
    assert R is not None
    val,v,parts=R
    assert {B for B,p,c in parts}==set(H)
    assert form(P,v)==val and gap_cmp(P,val)<=0
    if not S:
        assert val==0 and gap_cmp(P,0)==0
    sep+=1


sq=0
for m in range(2,15):
    for a in (Q(1,5),Q(1,3),Q(1,2),Q(7,8)):
        P=cycle(m,a)
        true=4*float(a)*(1-float(a))*sin(pi/m)**2
        if m in (2,3,4,6):
            exact=4*a*(1-a)*{2:Q(1),3:Q(3,4),4:Q(1,2),6:Q(1,4)}[m]
            assert gap_cmp(P,exact)==0
        else:
            # Only this control brackets a transcendental expression numerically.
            t=Q(true)
            e=Q(1,10**11)
            assert gap_cmp(P,t-e)==1 and gap_cmp(P,t+e)==-1
        sq+=1


def solve(a,B):
    if not a:
        return ()
    x=a[0]
    for i,j in combinations(range(1,len(a)),2):
        if x[1]+a[i][1]+a[j][1]==B:
            R=solve(tuple(y for k,y in enumerate(a) if k not in {0,i,j}),B)
            if R is not None:
                return ((x[0],a[i][0],a[j][0]),)+R
    return None


yes=no=padcases=0
for k in (2,3,4):
    y=z=0
    for B in range(8,32):
        V=[x for x in range(1,B) if B<4*x<2*B]
        for a in combinations_with_replacement(V,3*k):
            if sum(a)!=k*B:
                continue
            exact=solve(tuple(enumerate(a)),B) is not None
            if (exact and y>=14) or (not exact and z>=14):
                continue
            a1,B1=pad(a,B)
            R=solve(tuple(enumerate(a1)),B1)
            assert (R is not None)==exact
            p,q,edges,t=gen(a,B)
            m=len(p)
            C=max(q)
            h=m-1
            assert h>=4 and not h%2 and sum(p)==sum(q)==1
            assert sum(x==C for x in q)==h*h//2
            assert h//2-1<p[1]/C-Q(1,2)<h//2
            assert t==m*C/4
            if a1!=a:
                padcases+=1
            if R is not None:
                P=build(a1,B1,R)
                assert sum(x>0 for row in P for x in row)==edges
                assert unpack(P)[1:]==(p,q)
                assert tree(P)["equality"] and gap_cmp(P,t)==0
                y+=1
            else:
                z+=1
            if y==14 and z==14:
                break
        if y==14 and z==14:
            break
    assert y==14 and z==14,(k,y,z)
    yes+=y
    no+=z

print(f"PASS {tr} exact tree spectra, {sharp} shared-margin sharp pairs, "
      f"{sep} separator witnesses, {sq} square cycles, {yes+no} padding/reduction cases "
      f"({yes} spectral YES witnesses, {no} partition NO, {padcases} padded)")
