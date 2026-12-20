"""#661 full author replay. Standard library + switch_ribbon_hall (A184)."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import factorial
from random import Random
from switch_ribbon_hall import quadratic_ribbon_volume as rib, mixed_monomial as mc, robust_face_hall as hall

# Independent check: true interval image volume by Simpson (quadratic exact).
rng=Random(651661)
for _ in range(160):
    l=tuple(Q(rng.randrange(12),rng.randrange(1,21)) for _ in range(5))
    t=Q(rng.randrange(1,16),70)
    a,b,c,d,h=l
    width=(a+b)*t
    X0=c*t
    Y0=d*t
    J=a+b+c+d
    midpoint=(X0+width/2)*(Y0+width/2)
    expected=h*J*width*(X0*(Y0+width)+4*midpoint+(X0+width)*Y0)/6
    assert rib(width,X0,Y0,J,h)==expected
assert rib(1,0,0,1,1)==Q(1,6) # Both endpoints have zero conditional product.

# Independent sparse polynomial multiplication; not relying on 0/1 extraction.
def add(*ls):
    d={}
    for pp in ls:
        for mon,c in pp.items():
            d[mon]=d.get(mon,0)+c
    return d
def mul(*ls):
    d={(0,0,0,0,0):Q(1)}
    for pp in ls:
        out={}
        for (p,c),(q,b) in product(d.items(),pp.items()):
            m=tuple(i+j for i,j in zip(p,q))
            out[m]=out.get(m,0)+b*c
        d=out
    return d
def scal(c,y):
    return {p:c*v for p,v in y.items()}
L=[{tuple(int(i==j) for i in range(5)):Q(1)} for j in range(5)]
a,b,c,d,h=L
alpha=add(a,b)
beta=add(alpha,c,d)
target=(1,1,1,1,1)
p1=mul(h,beta,alpha,c,d)
p2=scal(Q(1,2),mul(h,beta,alpha,alpha,add(c,d)))
p3=scal(Q(1,6),mul(h,beta,alpha,alpha,alpha))
assert tuple(pp.get(target,0) for pp in (p1,p2,p3))==(2,2,0)
O=mul(h,add(a,c),add(a,c),add(b,d),add(b,d))
Sleft=mul(h,add(alpha,c),add(alpha,c),d,d)
Sright=mul(h,add(alpha,d),add(alpha,d),c,c)
assert tuple(pp.get(target,0) for pp in (O,Sleft,Sright))==(4,0,0)
assert mc(3,lambda l: l[0]*l[1]*l[2])==Q(1,6)
for t in (Q(1,24),Q(1,12),Q(1,7),Q(1,5)):
    def switch(l):
        a,b,c,d,h=l
        return rib((a+b)*t,c*t,d*t,a+b+c+d,h)
    assert mc(5,switch)==t**3/Q(30)
    pairs=((t,t),(t/2,t),(t,t/2),(t*Q(4,3),t*Q(3,4)))
    for u,v in pairs:
        assert mc(5,lambda e:e[4]*(e[0]+e[2])**2*(e[1]+e[3])**2*u*v)==u*v/30
        assert mc(5,lambda e:e[4]*(e[0]+e[1]+e[2])**2*e[3]**2*u*v)==0
        assert mc(5,lambda e:e[4]*(e[0]+e[1]+e[3])**2*e[2]**2*u*v)==0

# Mathematical slope-support controls at and off switches.
def pattern(u,v,a,b):
    A,B=u/a,v/b
    if max(A,B)<=0:
        return ((0,0),)
    if A>B:
        return ((1,0),)
    if A<B:
        return ((0,1),)
    return ((1,0),(0,1))
for u,v in product(map(Q,("-1/8","0","1/12","1/9","1/6")),repeat=2):
    F=pattern(u,v,1,1)
    assert not hall((F,F))["passes"]
    G=pattern(u,v,1,2),pattern(u,v,2,1)
    expected=(u>0 and v>0 and v<2*u and u<2*v)
    assert hall(G)["passes"]==expected

# Full choices and permutations are independent checks of the subset test.
count=0
for k in range(1,6):
    for _ in range(45):
        fs=tuple(tuple(tuple(rng.randrange(3) for _ in range(k)) for _ in range(rng.randrange(1,4)))
                 for _ in range(k))
        eps=list(permutations(range(k)))
        expected=all(any(all(R[i][p[i]]>0 for i in range(k)) for p in eps) for R in product(*fs))
        answer=hall(fs)
        assert answer["passes"]==expected
        if not expected:
            H,C,V=answer["slots"],set(answer["columns"]),answer["chosen_vertices"]
            assert len(H)>len(C)
            assert all(not fs[i][j][x] for i,j in zip(H,V) for x in range(k) if x not in C)
        count+=1
print(f"#661: 160 exact joint quadratures, independent 5-color coefficients, "
      f"{count} exhaustive whole-face comparisons, paired angle controls: OK")
