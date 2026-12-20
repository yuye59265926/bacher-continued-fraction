"""#664 author replay, A187 plus standard library, exact rational arithmetic."""
from fractions import Fraction as Q
from itertools import combinations,product
from random import Random
from angular_ribbon_law import ribbon_coefficient as cc, joint_interval_volume as jv, polygon_slope_jumps as pj, segment_mixture_jumps as sj

def det_at(alpha,beta,q,k,z):
    a=alpha+beta
    x=beta*q[0]+z
    y=beta*q[1]
    return (a+k*x)*(a-k*x)-(k*y)**2

def simpson(alpha,beta,q,k):
    return (beta*alpha/3)*(det_at(alpha,beta,q,k,-alpha)+4*det_at(alpha,beta,q,k,0)+
                           det_at(alpha,beta,q,k,alpha))

def color(f):
    return sum((-1)**(4-sum(l))*f(sum(l[:3]),l[3]) for l in product((0,1),repeat=4))/Q(24)

rng=Random(663664)
fiber=0
for k in map(Q,("0","1/4","1/2","2/3","1")):
    for i in range(60):
        alpha,beta=Q(rng.randrange(15),17),Q(rng.randrange(15),19)
        q=Q(rng.randrange(-6,7),11),Q(rng.randrange(-6,7),13)
        assert q[0]*q[0]+q[1]*q[1]<=1
        assert simpson(alpha,beta,q,k)==jv(alpha,beta,q,k)
        assert color(lambda a,b:simpson(Q(a),Q(b),q,k))==cc(k)
        fiber+=1

# At the same full width, collapsed ordinary moments give false answers.
assert color(lambda a,b: b*(2*a)*det_at(a,b,(0,1),Q(1),0))==Q(1,2)
assert color(lambda a,b: b*(2*a)*det_at(a,b,(0,1),Q(1),a))==0
assert cc(1)==Q(1,3)

# Independent active slope check by values strictly on either side of
# all crossings (no querying the slope range at the tie itself).
def tangent_switches(P,a):
    L=tuple((a*x,y) for x,y in P)
    T=sorted({(c-b)/(m-n) for (b,m),(c,n) in combinations(L,2) if m!=n})
    if not T:
        return ()
    ret=[]
    left=T[0]-1
    before=max(L,key=lambda x:x[0]+left*x[1])[1]
    for j,t in enumerate(T):
        right=(t+T[j+1])/2 if j+1<len(T) else t+1
        after=max(L,key=lambda x:x[0]+right*x[1])[1]
        if t>0 and after>before:
            ret.append((t,after-before))
        before=after
    return tuple(ret)
polygons=0
for _ in range(120):
    P=tuple(set((Q(rng.randrange(-6,7),11),Q(rng.randrange(-6,7),11)) for j in range(9)))
    a=Q(rng.randrange(1,10),7)
    assert pj(P,a)==tangent_switches(P,a)
    polygons+=1

# Explicit finite Minkowski unions of segment generators, compared to
# their known impulse measure. Vertices need not be ordered.
for n in range(2,7):
    scale=Q(1,50)
    ts=tuple(Q(j+1,2) for j in range(n))
    ww=tuple(Q(j+1,5) for j in range(n))
    a=Q(2)
    vertices=[]
    for flags in product((0,1),repeat=n):
        total=tuple(scale*sum(flag*w*(-t/a if c==0 else 1)
                              for flag,w,t in zip(flags,ww,ts)) for c in range(2))
        vertices.append(total)
    assert pj(vertices,a)==sj(zip(ts,ww),scale)

# Discrete Cantor controls: prescribed law on each stage cylinder,
# not a numerical proof of the nonatomic limit in the paper.
for depth in range(1,9):
    intervals=tuple((1+sum(Q(2*b,3**j) for j,b in enumerate(bseq,1)),Q(1,3**depth))
                    for bseq in product((0,1),repeat=depth))
    discrete=sj(((l+h/2,Q(1,2**depth)) for l,h in intervals),Q(1,5))
    assert sum(w for t,w in discrete)==Q(1,5)
    assert all(l<t<l+h and w==Q(1,5*2**depth)
               for (t,w),(l,h) in zip(discrete,intervals))
    assert all(not Q(4,3)<t<Q(5,3) for t,w in discrete)
assert pj(((0,0),(1,0),(0,1)),1)==((1,1),)
assert pj(((0,0),(1,0),(0,1)),1,t_min=1)==()
print(f"#664: {fiber} rational matrix ribbons (independent Simpson/color), "
      f"{polygons} angular polygon controls, explicit segments and Cantor-stage checks: OK")
