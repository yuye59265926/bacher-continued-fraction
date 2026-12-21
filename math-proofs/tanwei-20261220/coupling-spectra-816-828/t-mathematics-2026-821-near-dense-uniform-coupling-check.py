#!/usr/bin/env python3
"""Author exact check for #821/A344; Python standard library."""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

T=run_path(str(Path(__file__).with_name("t-tool-2026-near-dense-uniform-coupling.py")))
Q,high,opt,oracle,verify,shape,rz=[T[k] for k in
    ("Quad","high_x","optimal","entry_oracle","spectral_check","equality_shape","row_zero_lower_squared")]

assert Q(-7,3,5)<0 and Q(7,-3,5)>0 and Q(0,-1,3)<0
assert Q(-7,4,7)>0 and Q(1,1,9)==4
x=Q(1,1,3)
assert x*x==Q(4,2,3) and 1/x==Q(-F(1,2),F(1,2),3)

nplat=0
for m in range(2,17):
    for z in range(m+1):
        rho,M=opt(m,z)
        assert sum(x==0 for row in M for x in row)>=z
        assert verify(M,rho)
        if z:
            assert not verify(M,rho-F(1,10*m**4))
        nplat+=1

ineq=0
for m in range(16,1001):
    R=Q(0,F(1,m-2),2)
    u=F(2,m-1)
    A=rz(m,2)+F(m*(m-1),(m-3)*(m-2))*(R-u)*(R-u)
    assert A>R*R and rz(m,3)>R*R and F(2,m-2)>R
    if m<=130:
        prev=F(0)
        for s in range(1,m//3+1):
            x=high(m,s)
            R2=2*x*x
            assert prev<R2<=R*R
            prev=R2
            assert x>=F(1,m-1)
    ineq+=1

nfull=0
for m in range(16,30):
    for s in sorted({1,2,3,m//3}):
        rho,M=opt(m,m+s)
        assert verify(M,rho)
        assert not verify(M,rho-F(1,10*m**5))
        z,rd,cd,components=shape(M)
        assert z==m+s
        assert sorted(rd)==sorted(cd)==[1]*(m-s)+[2]*s
        assert components=={3:s,1:m-2*s}
        nfull+=1


def dot(X,Y):
    return sum(u*v for u,v in zip(X,Y))


def times(M,v):
    return tuple(dot(row,v) for row in M)


def check_blocks(m,s):
    rho,cell=oracle(m,m+s)
    # Validate compactly represented row and column values, then invariant eigenblocks.
    E=[tuple(cell(i,j) for j in range(m)) for i in range(m)]
    assert all(sum(row)==1 for row in E)
    assert all(sum(col)==1 for col in zip(*E))
    a,b=tuple(int(i<s)-F(s,m) for i in range(m)),tuple(int(i<2*s)-F(2*s,m) for i in range(m))
    assert tuple(a[i]*rho for i in range(m))==times(E,times(E,a))
    assert tuple(b[i]*rho for i in range(m))==times(E,times(E,b))
    if s>1:
        z=[0]*m
        z[0],z[1]=1,-1
        assert tuple(i*rho for i in z)==times(E,times(E,z))
    assert cell(2*s,2*s+1)*cell(2*s,2*s+1)<=rho


nblk=0
for m in (16,17,25,40,55,70,101,125):
    for s in sorted({1,2,m//3}):
        check_blocks(m,s)
        nblk+=1

# One missing cell, then a matching of missing cells, give exactly the same norm.
# >m zeros still satisfy the naive Frobenius bound but it is strictly smaller
# than the sharp norm already at m+1 for these support ranges.
for m in range(16,100):
    rho,_=oracle(m,m+1)
    naive=F(m+1,(m*m-m-1)*(m-1))
    assert rho>naive
print(f"PASS {nplat} plateau matrices, {nfull} exact quadratic spectral pairs, "
      f"{nblk} invariant-block certificates, {ineq} overlap/high-degree tests, "
      "matching/degree and Frobenius controls")
