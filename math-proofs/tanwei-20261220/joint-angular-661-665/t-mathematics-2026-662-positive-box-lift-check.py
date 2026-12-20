"""Frozen author replay #662: A185 plus standard library."""
from fractions import Fraction as Q
from itertools import combinations,permutations
from math import factorial
from random import Random
from positive_box_lift import interval_box_volume as vol, common_interval_mixed as mv, offset_interval_atoms as atoms

def areas(vertices):
    return abs(sum(x*t-y*s for (x,y),(s,t) in zip(vertices,vertices[1:]+vertices[:1])))/Q(2)
T=[(0,0),(1,0),(0,1)]
S=[(0,0),(2,0),(2,1),(0,3)]
TplusS=[(0,0),(3,0),(3,1),(0,4)]
assert [areas(v) for v in (T,S,TplusS)]==[Q(1,2),4,Q(15,2)]
assert atoms(((0,1,0,(1,)),(0,2,0,(3,))),(0,),(1,))==((0,Q(3,2)),)

def product_poly(factors):
    ans=[Q(1)]
    for a,b in factors:
        nxt=[Q(0)]*(len(ans)+1)
        for j,v in enumerate(ans):
            nxt[j]+=a*v
            nxt[j+1]+=b*v
        ans=nxt
    return ans

def independent(colors,marks,E):
    # Change p=L+(R-L)t. Each factor is now independently linear in
    # colors. Assign one distinct color to each factor, then integrate in t.
    d=len(colors)
    out=Q(0)
    for perm in permutations(range(d)):
        lo,hi,A=colors[perm[0]]
        width=hi-lo
        factors=[]
        for j,i in zip(marks,perm[1:]):
            x,y,B=colors[i]
            factors.append((B[j]-E[j]*x,-E[j]*(y-x)))
        out+=width*sum(a/(e+1) for e,a in enumerate(product_poly(factors)))
    return out/factorial(d)

def active_at(colors,w):
    return [(l,r,A) if w==c else (l,l,A) if w<c else (r,r,A) for l,r,c,A in colors]

C=((0,1,0,(1,2,2,3)),(0,2,0,(3,2,4,3)),
   (0,1,1,(2,1,3,2)),(0,3,2,(3,4,5,3)))
E=(1,1,1,1)
higher=[]
for mark in combinations(range(4),3):
    output=atoms(C,mark,E)
    assert all(independent(active_at(C,w),mark,E)==val>0 for w,val in output)
    assert tuple(w for w,_ in output)==(0,1,2)
    higher.append((mark,output))
assert vol(0,5,())==5 and vol(1,1,((1,-1),(4,-2)))==0
assert mv(((0,1,(0,)),(0,1,(0,))),(0,),(0,))==0

# Different cones and offsets, repeated labels and positive/negative slopes.
rng=Random(660662)
cases=0
for k in range(1,6):
    for _ in range(35):
        E=tuple(Q(rng.randrange(-3,4),rng.randrange(1,4)) for __ in range(4))
        labels=tuple(rng.randrange(4) for __ in range(k))
        C=[]
        for __ in range(k+1):
            l=Q(rng.randrange(-4,4),rng.randrange(1,4))
            r=l+Q(rng.randrange(5),rng.randrange(1,4))
            c=rng.randrange(-1,3)
            A=tuple(max(e*l,e*r)+Q(rng.randrange(5),rng.randrange(1,5)) for e in E)
            C.append((l,r,c,A))
        actual=dict(atoms(C,labels,E))
        for w in sorted(set(c for l,r,c,A in C)):
            active=active_at(C,w)
            expected=independent(active,labels,E)
            assert expected>=0 and actual.get(w,0)==expected
            cases+=1

# Rank-one smooth-family obstruction: exact rational representatives of
# distinct kernel directions; the continuum argument is the proof in text.
samples=[]
for u in map(Q,("0","1/7","1/5","2/7","1/3","2/3","1")):
    p,q=(1-u*u)/(1+u*u),2*u/(1+u*u)
    assert p*p+q*q==1 and (1+p)*(1-p)-q*q==0
    samples.append((1+p,q))
for a,b in combinations(samples,2):
    assert a[0]*b[1]!=a[1]*b[0]

print("Three-cut four-ridge offset atoms:",higher)
print(f"#662: independent exact mixed interval coefficients at {cases} centers; "
      "minimal area, overcomplete labels, and rank-one controls: OK")
