"""Author replay for #625/A148. Exact Fraction arithmetic."""
from fractions import Fraction as F
from itertools import product
from random import Random
from quota_rounding_budget import charge_budget, transfer_girth, determinant

def certify(data):
    z=data["leak"];l=data["chart_norm_square"];d=data["diag_weight"]
    if data["spectral_rounding_chart"] and z<=F(1,100):
        assert d<=l**3 and abs(z-l)<=l*l+l**3
        assert data["tv_bound_square"]<=(z/2+3*z*z)**2

def cycle(g,u):
    return [[u if (j+1)%g==i else 0 for j in range(g)] for i in range(g)]

def cycle_measurement(T,u,d):
    g=len(T); raw=[]
    for eps in product((-1,1),repeat=g):
        C=[[F(i==j)+eps[i]*T[i][j] for j in range(g)] for i in range(g)]
        mass=determinant(C)**2/(2**g*d["total_normalizer"])
        raw.append((eps,mass))
    assert sum(m for _,m in raw)==d["sector_mass"]
    probs=[(e,m/d["sector_mass"]) for e,m in raw]
    assert sum(abs(m-F(1,2**g)) for _,m in probs)/2==u**g/(1+u**(2*g))
    assert all(sum(m for eps,m in probs if eps[k]==1)==F(1,2) for k in range(g))
    return probs

def main():
    cy=0
    for g in range(2,8):
        for den in (30,60,120):
            u=F(1,den);T=cycle(g,u);groups=tuple(range(g))
            d=charge_budget(T,groups,groups)
            assert d["girth"]==g and d["spectral_rounding_chart"]
            assert d["balanced_by_order"]==(F(1),)+(F(0),)*(g-1)+(u**(2*g),)
            assert d["sector_mass"]==(1+u**(2*g))/(1+u*u)**g
            cycle_measurement(T,u,d)
            certify(d);cy+=1
    # Exact nonzero cubic diagonal in genuine local spectral charts.
    nd=0
    for x in (F(1,20),F(1,30),F(1,100)):
        for y in (x/2,2*x/3,3*x/4):
            a=x/(1+x*x);b=y/(1+y*y)
            A=[[b*x-a*y,b*x+a*y],[a*x+b*y,a*x-b*y]]
            d=charge_budget(A,(0,2),(0,1),1/(2*(a*a+b*b)))
            assert d["spectral_rounding_chart"] and 0<d["diag_weight"]<=d["chart_norm_square"]**3
            assert d["balanced_by_order"]==(F(1),d["diag_weight"],F(0))
            certify(d);nd+=1
    # Dense bidirectional transfer blocks, no local edges.
    rng=Random(625);de=0
    for case in range(24):
        g=2+case%2; groups=(0,)*g+(1,)*g
        T=[[F(rng.randint(-3,3),200) if groups[i]!=groups[j] else 0
            for j in range(2*g)] for i in range(2*g)]
        d=charge_budget(T,groups,groups)
        assert d["spectral_rounding_chart"] and d["girth"]==2
        lambda01=sum(T[i][j]**2 for i in range(g) for j in range(g,2*g))
        lambda10=sum(T[i][j]**2 for i in range(g,2*g) for j in range(g))
        assert d["balanced_by_order"][2]==lambda01*lambda10
        certify(d);de+=1
    # Transfer DAG exact factorization, and deliberate local-loop countercontrol.
    dag=0
    for n in range(2,7):
        for k in range(5):
            X=[[F(rng.randint(-3,3),19) if i<j else 0 for j in range(n)] for i in range(n)]
            a=charge_budget(X,range(n),range(n))
            assert a["girth"] is None and a["tv_bound_square"]==0
            dag+=1
    loop=charge_budget([[F(1,15)]],[0],[0])
    assert not loop["spectral_rounding_chart"] and loop["girth"]==1
    assert loop["sector_mass"]==1 and loop["tv_bound_square"]>0
    # Exact lower-envelope grid for the two-group sharpness proof.
    bounds=0
    for t in (F(1,1000),F(1,20),F(1,4),F(1,2),F(1)):
        for i,j in product(range(-30,31),repeat=2):
            a,b=F(i,30),F(j,30)
            diff=abs(t-a*b)
            dd=(max(diff,abs(a+b))+max(diff,abs(a-b)))/4
            assert (1+dd)**2>=1+t
            bounds+=1
    print(f"{cy} cycle physical-measurement controls, {nd} nonzero diagonal charts, {de} dense two-way charts")
    print(f"{dag} exact DAG factorizations, 1 local-loop countercontrol, {bounds} product lower-envelope checks")

if __name__=="__main__":main()
