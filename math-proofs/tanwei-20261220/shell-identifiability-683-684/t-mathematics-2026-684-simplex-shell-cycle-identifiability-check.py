"""Author replay #684; actual rational 3D slope hulls, not only tree certificates."""
from fractions import Fraction as F
from math import factorial,lcm
from itertools import combinations,permutations,product
from random import Random
from pathlib import Path
import importlib.util
import sys
if "_a207" not in sys.modules:
    s=importlib.util.spec_from_file_location("_a207",Path(__file__).with_name(
        "t-tool-2026-simplex-shell-cycle-identifiability.py"))
    m=importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    sys.modules["_a207"]=m
A=sys.modules["_a207"]

def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def det3(a,b,c):
    return dot(a,cross(b,c))
def turn(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])

def hull_volume(points):
    P=sorted(set(points))
    if len(P)<4:
        return F(0)
    den=lcm(*(F(x).denominator for p in P for x in p))
    P=[tuple(int(x*den) for x in p) for p in P]
    n=len(P)
    origin=P[0]
    Ws=[sub(p,origin) for p in P[1:]]
    if not any(det3(a,b,c) for a,b,c in combinations(Ws,3)):
        return F(0)
    faces={}
    for i,j,k in combinations(range(n),3):
        a,b,c=P[i],P[j],P[k]
        normal=cross(sub(b,a),sub(c,a))
        if not any(normal):
            continue
        scores=[dot(normal,sub(p,a)) for p in P]
        if min(scores)<0<max(scores):
            continue
        face=tuple(i for i,v in enumerate(scores) if not v)
        faces[face]=next(i for i,x in enumerate(normal) if x)
    sump=tuple(sum(p[i] for p in P) for i in range(3))
    total=0
    for I,k in faces.items():
        pts=sorted((tuple(x for j,x in enumerate(P[i]) if j!=k),i) for i in I)
        lo=[];hi=[]
        for seq,h in ((pts,lo),(pts[::-1],hi)):
            for q in seq:
                while len(h)>1 and turn(h[-2][0],h[-1][0],q[0])<=0:
                    h.pop()
                h.append(q)
        J=[v for p,v in lo[:-1]+hi[:-1]]
        W=[sub(tuple(n*x for x in P[i]),sump) for i in J]
        total+=sum(abs(det3(W[0],W[j],W[j+1])) for j in range(1,len(W)-1))
    return F(total,6*den**3*n**3)

def slope_vertices(row,t,x):
    scores=[F(0)]+[c*y-t for c,y in zip(row,x)]
    n=len(row)
    out=[]
    if scores[0]==max(scores):
        out.append((F(0),)*n)
    for i,c in enumerate(row):
        if scores[i+1]==max(scores):
            out.append(tuple(c if i==j else F(0) for j in range(n)))
    return out

def true_polarized_volume(faces):
    n=len(faces)
    ans=F(0)
    for k in range(1,n+1):
        for I in combinations(range(n),k):
            P=[tuple(map(sum,zip(*v))) for v in product(*(faces[i] for i in I))]
            ans+=(-1)**(n-k)*hull_volume(P)/factorial(n)
    return ans

rng=Random(684)
ct=0
for case in range(48):
    q=F(1,2)
    mat=([[1,1,q],[q,1,1],[1,q,1]] if case%8==0 else
         [[1,q,q],[q,1,q],[q,q,1]] if case%8==1 else
         [[F(rng.randrange(5),3) for j in range(3)] for i in range(3)])
    # Force at least one positive matching, not necessarily diagonal optimum.
    for i in range(3):
        mat[i][i]=max(mat[i][i],F(1,3))
    t=[F(rng.randrange(1,6),3) for i in range(3)]
    if case%8==0:
        t=[F(0)]*3 if case==0 else [F(2)]*3
    P=A.normalize(mat)
    x,w,cert=A.threshold_atom(P,t,True)
    faces=[slope_vertices(row,z,x) for row,z in zip(mat,t)]
    assert true_polarized_volume(faces)==w
    reordered=tuple(x[j]/d for j,d in zip(P['perm'],P['scale']))
    assert reordered==cert['z']
    for i,j in enumerate(cert['parent']):
        if j is not None:
            assert cert['dist'][j]<cert['dist'][i]
    ct+=1

# All 64 three-vertex unit/half edge graphs. Brute permutation uniqueness
# is checked against block dimension, and every nonsingleton is actually
# constrained to equal normalized coordinates on projected data.
graphct=0
for off in product((F(1),F(1,2)),repeat=6):
    it=iter(off)
    B=[[F(1) if i==j else next(it) for j in range(3)] for i in range(3)]
    P=A.normalize(B)
    assert (len(P['blocks'])==3)==(P['optimal_count']==1)
    for t in ((1,2,3),(3,2,1),(2,3,1),(0,0,1)):
        x,w=A.threshold_atom(P,t)
        coords=[x[j]/d for j,d in zip(P['perm'],P['scale'])]
        assert all(len(set(coords[i] for i in X))==1 for X in P['blocks'])
    graphct+=1

cutct=0
for case in range(24):
    B=[[F(rng.randrange(1,7),4) for j in range(3)] for i in range(3)]
    P=A.normalize(B)
    atoms0=[[(F(rng.randrange(5),3),F(rng.randrange(6),7)) for _ in range(4)] for i in range(3)]
    M=A.atomic_pushforward(P,atoms0)
    for _ in range(5):
        b=[F(rng.randrange(8),4) for j in range(3)]
        left=sum(w for x,w in M.items() if all(u<=v for u,v in zip(x,b)))
        cuts=A.threshold_cdf_cut(P,b)
        right=P['mass']*A.prod(sum(w for t,w in nu if t<=r) for nu,r in zip(atoms0,cuts))
        assert left==right
        cutct+=1

B=[[1,1,F(1,2)],[F(1,2),1,1],[1,F(1,2),1]]
P=A.normalize(B)
assert P['blocks']==((0,1,2),)
for I in combinations(range(3),2):
    slice_plan=A.normalize([[B[i][j] for j in I] for i in I])
    assert slice_plan['optimal_count']==1
    assert len(slice_plan['blocks'])==2

# In a full open max/min<2 band, the F ratio exactly recovers one CDF;
# in a partial collapse only block CDF products are needed.
P=A.normalize([[F(1) if i==j else F(1,2) for j in range(3)] for i in range(3)])
for i in range(3):
    for r in (F(1,3),F(2,3),F(4,3)):
        u=[r]*3
        v=u[:]
        v[i]=F(3,2)*r
        assert A.threshold_cdf_cut(P,u)==tuple(u)
        assert A.threshold_cdf_cut(P,v)==tuple(v)
        F0=A.prod(c**(j+1) for j,c in enumerate(u))
        F1=A.prod(c**(j+1) for j,c in enumerate(v))
        assert F1/F0==F(3,2)**(i+1)


P=A.normalize([[1,1,F(1,2)],[1,1,F(1,2)],[F(1,2),F(1,2),1]])
assert P['blocks']==((0,1),(2,))
def atoms(cumulative):
    return tuple((i+1,cumulative[i]-(cumulative[i-1] if i else 0))
                 for i in range(len(cumulative)))
same3=atoms([1,2,3])
Q1=[atoms([1,2,4]),atoms([2,5,9]),same3]
Q2=[atoms([1,F(5,2),6]),atoms([2,4,6]),same3]
assert Q1[0]!=Q2[0] and Q1[1]!=Q2[1]
assert A.atomic_pushforward(P,Q1)==A.atomic_pushforward(P,Q2)
assert A.atomic_pushforward(P,Q2)!=A.atomic_pushforward(P,[Q2[0],Q2[1],atoms([1,2,4])])

print(f"#684 replay: {ct} true 3D slope-hull polarizations, {graphct} unit graphs,")
print(f"{cutct} atomic CDF cuts, open/partial/joint collapse controls passed")
