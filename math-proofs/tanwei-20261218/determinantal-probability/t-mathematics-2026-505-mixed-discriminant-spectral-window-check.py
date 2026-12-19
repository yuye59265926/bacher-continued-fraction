#!/usr/bin/env python3
"""Exact author replay for #505."""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb,factorial
import copy
import json
from pathlib import Path
import random
import subprocess
import sys
import mixed_discriminant_spectral_window as tool


def determinant(A):
    A=[row[:] for row in A]
    n=len(A);sgn=1;last=F(1)
    for j in range(n-1):
        i=next((i for i in range(j,n) if A[i][j]),None)
        if i is None: return F(0)
        if i!=j:
            sgn*=-1;A[i],A[j]=A[j],A[i]
        pivot=A[j][j]
        for i in range(j+1,n):
            for k in range(j+1,n):
                A[i][k]=(A[i][k]*pivot-A[i][j]*A[j][k])/last
        last=pivot
    return sgn*A[-1][-1]


def md_multilinear(A):
    n=len(A); S=F(0)
    for m in range(1,n+1):
        for I in combinations(range(n),m):
            M=[[sum(A[k][i][j] for k in I) for j in range(n)] for i in range(n)]
            S+=(-1)**(n-m)*determinant(M)
    return S/factorial(n)


def cert(H,delta):
    n=len(H)
    B=[[[str((M[i][j]+(i==j))/n) for j in range(n)] for i in range(n)] for M in H]
    return {"kind":"tuple","matrices":B,"delta_bound":str(delta)}


def exact_ratio(H):
    n=len(H)
    return md_multilinear([[[M[i][j]+(i==j) for j in range(n)]
                            for i in range(n)] for M in H])


def random_centered(n,rng,delta):
    Ms=[]
    for k in range(n):
        A=[[F(0) for _ in range(n)] for _ in range(n)]
        for i in range(n):
            for j in range(i,n):
                A[i][j]=A[j][i]=F(rng.randrange(-4,5))
        t=sum(A[i][i] for i in range(n))/n
        for i in range(n): A[i][i]-=t
        Ms.append(A)
    center=[[sum(A[i][j] for A in Ms)/n for j in range(n)] for i in range(n)]
    Y=[[[A[i][j]-center[i][j] for j in range(n)] for i in range(n)] for A in Ms]
    m=max(sum(map(abs,row)) for A in Y for row in A)
    return [[[a*delta/m for a in row] for row in A] for A in Y]


def independent_der(n,k):
    tot=0
    for p in permutations(range(k)):
        if any(a==b for a,b in enumerate(p)): continue
        c=0; seen=set()
        for a in range(k):
            if a in seen: continue
            c+=1
            while a not in seen:
                seen.add(a);a=p[a]
        tot+=n**c
    return tot


def formula_coefficient(H,k):
    # Independent use of determinant via evaluating at t=0,...,n and
    # Lagrange-interpolating the chosen scalar coefficient.
    n=len(H);out=F(0)
    for r in range(n+1):
        y=exact_ratio([[[a*r for a in row] for row in A] for A in H])
        l=[F(1)]
        for s in range(n+1):
            if s==r: continue
            new=[F(0)]*(1+len(l))
            for i,a in enumerate(l): new[i]-=s*a;new[i+1]+=a
            l=[a/(r-s) for a in new]
        out+=y*l[k]
    return out


def paley_independent(q):
    n=q-1;m=n//2
    sq={i*i%q for i in range(1,q)}
    chi=lambda x: 0 if x%q==0 else (1 if x%q in sq else -1)
    assert sum(chi(i) for i in range(q))==0
    for s in range(q):
        assert sum(chi(i)*chi(i-s) for i in range(q))==(q-1 if s==0 else -1)
    a=F(q-1,4*q);b=1-2*a
    dist=[F(1)]
    for k in range(m):
        out=[F(0)]*(len(dist)+2)
        for i,p in enumerate(dist):
            for j,w in enumerate((a,b,a)):
                out[i+j]+=p*w
        dist=out
    assert sum(dist)==1
    return dist[m]


def run(cli=None):
    if cli is None:
        def cli(mode,data=None):
            cmd=[sys.executable,str(Path(tool.__file__))]+([mode] if mode else [])
            p=subprocess.run(cmd,input=None if data is None else json.dumps(data),
                             capture_output=True,text=True)
            return p.returncode,p.stdout
    assert tool.tail_factor(F(1,10),3)<F(1,4)
    assert tool.tail_factor(F(1,10),4)<F(3,20)
    nder=0
    for k in range(2,8):
        for n in (k,k+1,2*k,3*k):
            assert independent_der(n,k)==factorial(k)*tool.derweight_coeff(n,k)
            assert tool.kth_factor(n,k)<=tool.derweight_coeff(k,k)**2<6**k
            nder+=1

    rng=random.Random(505);nm=0;checks=0
    for n in range(2,7):
        for delta in (F(1,10),F(1,20),F(1,100)):
            for _ in range(3):
                H=random_centered(n,rng,delta)
                z=tool.solve(cert(H,delta));v=exact_ratio(H)
                assert F(z["normalized_ratio_lower"])<=v<=F(z["normalized_ratio_upper"])
                V=F(z["squared_deviation_sum"])
                assert abs(v-1-F(n,2*(n-1))*V)<=F(5,2)*delta*V
                nm+=1
                if n<=5 and _==0:
                    assert formula_coefficient(H,2)==F(z["quadratic_term"])
                    checks+=1
                    if n>=3:
                        assert formula_coefficient(H,3)==F(z["cubic_term"])
                        checks+=1
    for t in (F(1,40),F(-1,40),F(1,80),F(-1,125)):
        H=[[[F(i==j)*(2,-1,-1)[i]*a*t for j in range(3)] for i in range(3)] for a in (1,1,-2)]
        z=tool.solve(cert(H,4*abs(t)))
        assert F(z["cubic_term"])==-4*t**3
        assert exact_ratio(H)==1+3*t*t-4*t**3

    results=[]
    for q,delta in [(101,"1/10"),(109,"1/10"),(149,"1/12"),(197,"1/14"),(257,"1/16")]:
        s={"kind":"paley","prime":q,"delta_bound":delta,"compute_exact":True}
        out=tool.solve(s);p=paley_independent(q)
        assert F(out["actual_point_probability"])==p
        r=p/F(out["base_point_probability"])
        assert F(out["normalized_ratio_lower"])<=r<=F(out["normalized_ratio_upper"])
        assert abs(r-1-F(q-1,2*q*(q-2)))<=F(15,q*q)
        results.append(float(r))
    a=cli("--example")
    assert a[0]==0
    o=cli(None,json.loads(a[1]))
    assert o[0]==0 and json.loads(o[1])["prime"]==101

    small=random_centered(3,rng,F(1,10))
    good=cert(small,F(1,10))
    bad=[]
    for d in ("0","1/5"):
        w=copy.deepcopy(good);w["delta_bound"]=d;bad.append(w)
    w=copy.deepcopy(good);w["matrices"][0][0][0]="0";bad.append(w)
    w=copy.deepcopy(good);w["matrices"][0][0][0]=0.01;bad.append(w)
    bad.extend([{"kind":"paley","prime":105},{"kind":"paley","prime":113,
                                             "delta_bound":"1/12"}])
    for x in bad: assert cli(None,x)[0]==2
    print(f"{nder} independent weighted derangements; {nm} exact matrix ratios; "
          f"{checks} independent quadratic/cubic interpolations; "
          "4 sharp cubic checks; 5 independent Paley central coefficients; 6 rejections and CLI OK")
    print("Paley q=101 ratio",f"{results[0]:.12f}",
          "; uniform tail at delta=1/10",f"{float(tool.tail_factor(F(1,10),3)):.12f}")


if __name__=="__main__":
    run()
