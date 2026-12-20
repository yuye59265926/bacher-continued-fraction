"""Frozen #674 replay; A197 and standard library only."""
from fractions import Fraction as Q
from math import factorial,comb
from itertools import product
from ray_jet_obstructions import ray_jet_perturbation as pert, angular_certificate as cert, hidden_projective_hat as hat
from ray_jet_obstructions import exact_degree_obstruction as fixed, signed_angular_variations as vary

def fall(n,r):
    return factorial(n)//factorial(n-r)
def jet(F,r,s,x,y):
    return sum(v*fall(i,r)*fall(j,s)*x**(i-r)*y**(j-s)
               for (i,j),v in F.items() if i>=r and j>=s)
def evalp(F,x,y):
    return sum(v*x**i*y**j for (i,j),v in F.items())
def laurent_pi(i,j):
    # Constant Laurent coefficient of cos(theta)^i*sin(theta)^j.
    if (i+j)%2 or j%2:
        return Q(0)
    n=(i+j)//2
    const=sum(comb(i,k)*comb(j,n-k)*(-1)**(n-k) for k in range(i+1) if 0<=n-k<=j)
    return Q(2*(-1)**(j//2)*const,2**(i+j))
def energy_independent(F):
    terms=[]
    for (i,j),a in F.items():
        if i:
            terms.append(((i-1,j+1),-a*i))
        if j:
            terms.append(((i+1,j-1),a*j))
    return sum(a*b*laurent_pi(i+k,j+l) for ((i,j),a),((k,l),b) in product(terms,repeat=2))
jet_count=0
ray_sets=(((1,0),(0,1)),((1,0),(0,1),(1,1),(1,-1)),
          ((7,2),(3,-2),(-1,5)),((1,0),(1,2),(1,-3),(5,7),(0,1)))
for rays,J in product(ray_sets,range(6)):
    p,poly=pert(rays,J)
    result=cert(p,poly)
    mean=sum(v*laurent_pi(*ij) for ij,v in poly.items())
    assert result["angle_mean_over_pi"]==mean>0
    assert result["derivative_energy_over_pi"]==energy_independent(poly)
    assert result["variation_over_pi_beta"]==8*(p-1)*mean
    assert result["safe_epsilon"]>0
    for d in rays:
        for r,s in product(range(J+1),repeat=2):
            if r+s<=J:
                assert jet(poly,r,s,*d)==0
                jet_count+=1
    for t in map(Q,("-3/4","0","1/5","3/5")):
        # Exact rational points on the unit circle: displaced base Hessian
        # must stay positive at these points, an audit of the uniform bound.
        x,y=(1-t*t)/(1+t*t),2*t/(1+t*t)
        e=result["safe_epsilon"]
        Hxx=p*(1+(p-2)*x*x)+e*jet(poly,2,0,x,y)
        Hyy=p*(1+(p-2)*y*y)+e*jet(poly,0,2,x,y)
        Hxy=p*(p-2)*x*y+e*jet(poly,1,1,x,y)
        assert Hxx>0 and Hxx*Hyy>Hxy*Hxy

def dist(a,b):
    d=(a-b)%1
    return min(d,1-d)
for angles in ((0,Q(1,4),Q(1,2),Q(3,4)),(Q(1,7),Q(1,3),Q(2,5)),
               (0,1,2),(Q(1,61),Q(58,61),Q(9,19),Q(4,5))):
    data=hat(angles)
    assert min(dist(t,data["center"]) for t in angles)==data["gap"]/2
    assert 0<data["core"]<data["raw"]<data["outer"]<data["gap"]/2
    assert data["core"]+data["smoothing"]==data["raw"]
    assert data["raw"]+data["smoothing"]==data["outer"]
    # Every inner point plus any allowed rotation stays in the raw cap.
    for j,k in product((-1,0,1),repeat=2):
        assert abs(j*data["core"]+k*data["smoothing"])<=data["raw"]

# Simple cylindrical angle benchmark: P=(x^2+z^2)^2 has spherical a=1.
# Formula (2): 4*(p-1)/p * B(3/2,3/2) * (2*pi)*p^2 = 12*pi^2.
p=4
assert Q(4*(p-1),p)*Q(1,8)*2*p*p==12

assert fixed(((1,0),(-1,0),(0,1),(0,-1),(1,1)),1,4) is None
assert fixed(((1,0),(-1,0),(0,1),(0,-1)),1,4)=={(2,2):Q(1)}
signed={(4,2):Q(1),(2,4):Q(-1)}
for ray in ((1,0),(0,1)):
    assert jet(signed,0,0,*ray)==jet(signed,1,0,*ray)==jet(signed,0,1,*ray)==0
first,second=vary(6,signed)
assert first==0 and second<0
# Independently integrate the sums of squares by Laurent coefficients.
squared=sum(a*b*laurent_pi(i+k,j+l) for ((i,j),a),((k,l),b) in product(signed.items(),repeat=2))
assert second==-Q(8*5,6)*(4*squared+energy_independent(signed))

print(f"#674: {jet_count} prescribed exact ray jets; independent angular moments, "
      "convex perturbation and hidden-cap interval controls: OK")
