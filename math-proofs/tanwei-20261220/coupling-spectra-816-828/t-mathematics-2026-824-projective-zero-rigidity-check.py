"""Cold author replay of #824. Run with A347 beside this script."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from random import Random
import runpy
A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-projective-zero-rigidity.py")))
I,add,sub,mul,div,sq=(A[k] for k in ("I","add","sub","mul","div","sqrt"))
cert,planes,cubic,constants=(A[k] for k in ("certify","planes","cubic","constants"))
rng=Random(824347)
B=56

def smask(n,r):
    return [{(i+j)%n for j in range(r)} for i in range(n)]

def projective(p):
    pts=[(1,i,j) for i in range(p) for j in range(p)]+[(0,1,i) for i in range(p)]+[(0,0,1)]
    return [{j for j,b in enumerate(pts) if sum(x*y for x,y in zip(a,b))%p==0}
            for a in pts]

def combine(*blocks):
    out=[]
    for z in blocks:
        k=len(out)
        out.extend({j+k for j in row} for row in z)
    return out

def scramble(z):
    P=list(range(len(z))); Q=P.copy()
    rng.shuffle(P); rng.shuffle(Q)
    return [{Q[j] for j in z[i]} for i in P]

def contains(x,p):
    return x[0]<=p<=x[1]

def check_table(ans):
    M,z=ans["M"],ans["mask"]; m=len(M)
    for i,row in enumerate(M):
        col=[M[j][i] for j in range(m)]
        for seq in (row,col):
            assert sum(a for a,b in seq)<=1<=sum(b for a,b in seq)
        for j,x in enumerate(row):
            assert x[1]-x[0]<F(1,10**11)
            if j in z[i]: assert x==I(0)
            else: assert x[0]>0
    assert ans["rho"][0]>0

nc=np=n7=nD=0
for r in range(3,129):
    tau,b,k=constants(r,B)
    y=sq(r-1,B); assert tau[0]>div(I(1),sq(r+1,B))[1]
    for u in (0,1,2,r-1,r):
        h=I(u*u-(r-1))
        p=sub(add(y,div(h,mul(I(2),y))),mul(b,mul(h,h)))
        rem=mul(k,mul(mul(h,h),I(r*r-u*u)))
        if u!=r and u*u!=r-1: assert sub(sub(p,I(u)),rem)[0]>0
        nc+=1
for p in (2,3,5,7):
    z=projective(p); assert all(len(row)==p+1 for row in z)
    assert all(len(x&y)==1 for x,y in combinations(z,2))
    for q in ((1,2,3) if p<5 else (1,)):
        Z=scramble(combine(*([z]*q)))
        out=cert(Z,p+1,B); assert out["all_planes"] and len(out["blocks"])==q
        ans=planes(Z,p+1,B); check_table(ans); assert ans["rho"]==out["base"]
        np+=1
for m in range(7,82):
    possible=any((m-8*b)%7==0 for b in range(m//8+1))
    try:
        ans=cubic(m,B)
    except ValueError:
        assert not possible
        continue
    assert possible and sum(ans["sizes"])==m
    check_table(ans)
    out=cert(ans["mask"],3,B)
    assert out["all_planes"]==(m%7==0)
    assert out["rho_lower"]<=ans["rho"][1]
    if m%7: assert out["rho_lower"]>out["base"][1]
    if m>=42: assert ans["rho"][1]**2 < F(4,(m-1)*(m-4))
    n7+=1

z=[{(i+d)%8 for d in (0,1,3)} for i in range(8)]
for i in range(8):
    for j in range(8):
        assert len(z[i]&z[j])==2*(i==j)+1-(i==(j+4)%8)
assert cert(z,3,B)["blocks"][0]["E"]==48
a,b,g=constants(3,B)
t8=add(I(F(1,4)),div(I(F(1,2)),sq(3,B)))
assert F(1,2)<t8[0]<=t8[1]<a[0]
assert sub(a,I(F(1,2)))[0]>mul(I(F(2,3)),g)[1]
for p in (0,1,8,29):
    z=combine(*([projective(2)]*p+[smask(4,3)]))
    out=cert(z,3,B)
    assert not out["all_planes"] and out["base"][1]<out["rho_lower"]<=1/(F(len(z),2)-1)
z=combine(projective(2),smask(4,3)); z[0].add(10)
assert cert(z,3,B)["kind"]=="overdegree"
z[0]=set(range(len(z))); assert cert(z,3,B)["kind"]=="empty"
c=cert(smask(7,3),3,B)["blocks"][0]
assert c["n"]==7 and c["D"]>0 and not c["plane"]

def switch(rows,times):
    n=len(rows)
    z=[set(row) for row in rows]
    for _ in range(times):
        i,j=rng.sample(range(n),2)
        L=z[i]-z[j]; U=z[j]-z[i]
        if L and U:
            a=rng.choice(sorted(L)); b=rng.choice(sorted(U))
            z[i].remove(a); z[j].remove(b)
            z[i].add(b); z[j].add(a)
    return z

for r in range(3,7):
    for n in range(r+1,25):
        for k in (0,n,3*n):
            z=switch(smask(n,r),k)
            out=cert(z,r,B)
            for c in out["blocks"]:
                R=c["rows"]; l=len(R); d=r*(r-1)
                W=[[len(z[i]&z[j]) if i!=j else 0 for j in R] for i in R]
                t2=sum(x*x for row in W for x in row)
                t3=sum(W[i][j]*W[j][k]*W[k][i]
                       for i in range(l) for j in range(l) for k in range(l))
                quad=sum(x*(x-1)//2 for i,row in enumerate(W) for x in row[i+1:])
                assert c["D"]==t2-l*d==4*quad
                assert c["E"]==l*d+(d-2)*t2-t3
                if not c["plane"]:
                    assert c["tau_upper"]<constants(r,B)[0][0]
                nD+=1
print("PASS",nc,"polynomial checks;",np,"shuffled plane tables;",n7,
      "cubic tables;",nD,"independent dense component traces;",
      "Gram, right-size, dilution, overdegree and empty-line controls.")
