"""Cold replay for #835. Only same-directory A358 and Python stdlib."""
from pathlib import Path
from runpy import run_path
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from random import Random
m=run_path(str(Path(__file__).with_name("t-tool-2026-angle-port-crossover.py")))
fit,stable,qs,sib=(m[k] for k in ("fit","stable","qs","sibling_profile"))
edges=((0,2),(0,3),(0,1),(1,4))

def full(delta,gamma,w):
    # Full two-row Laplacian solve independently of the x,R optimizer.
    a,b,c,d=w
    L=[[0]*5 for _ in range(5)]
    for x,(i,j) in zip(w,edges):
        L[i][i]+=x;L[j][j]+=x;L[i][j]-=x;L[j][i]-=x
    A,B,C=L[0][0],L[0][1],L[1][1]
    det=A*C-B*B
    # Promote any rational matrix case to exact fractions.
    if isinstance(A,int):
        det=F(det)
    z0=((-1,0),(1,0),(0,2))
    rhs=[[-sum(L[i][j+2]*z0[j][v] for j in range(3)) for v in range(2)] for i in range(2)]
    z=[((C*rhs[0][0]-B*rhs[1][0])/det,(C*rhs[0][1]-B*rhs[1][1])/det),
       ((A*rhs[1][0]-B*rhs[0][0])/det,(A*rhs[1][1]-B*rhs[0][1])/det)]+list(z0)
    H=((C/det,-B/det),(-B/det,A/det))
    lengths=[];grad=[]
    for i,j in edges:
        x,y=(z[i][h]-z[j][h] for h in range(2))
        q=x*x+2*gamma*x*y+y*y
        lengths.append(q)
        var=(H[i][i] if i<2 else 0)+(H[j][j] if j<2 else 0)
        if i<2 and j<2:
            var-=2*H[i][j]
        grad.append(var+(1-delta)*q-1)
    return det,sum(w)-(1-delta)*sum(x*y for x,y in zip(w,lengths)),tuple(grad)

rng=Random(835358)
ang=[F(-1), F(1),F(0),F(3,5),F(-91,97),F(10**32-1,10**32), F(1,99991)]
ang.extend(F(rng.randrange(-b,b+1),b) for b in range(13,48))
solves=0
for g in ang:
    for de in (F(19,20),F(1,32),F(1,10**14)):
        x,R,w,det=fit(de,g)
        d,c,gg=full(de,g,w)
        assert det==d and c==2 and gg==(0,0,0,0),(de,g,gg)
        assert w[2]==w[3]
        assert all(z.sign()==1 for z in w) if abs(g)<1 else sorted(z.sign() for z in w)==[0,1,1,1]
        assert (3*x-1).sign() <= 0
        if abs(g)==1:
            assert sum(w)==2/de and d==F(4,3)/de**2
        if not g:
            assert w[0]==w[1]
        solves+=1

forms=0
for i in range(96):
    g=F(rng.randrange(-19,20),19)
    delta=F(rng.randrange(1,20),20)
    a,b,c,d=(F(rng.randrange(1,99),rng.randrange(1,31)) for j in range(4))
    det,cost,gg=full(delta,g,(a,b,c,d))
    A,S,xi=a+b,c+d,a-b
    k=c*d/S
    res=((xi-2*g*k)**2+4*(1-g*g)*k*k)/(A+k)+(c-d)**2/S
    assert det==S*(A+k) and cost==delta*(A+S)+(1-delta)*res
    forms+=1

with localcontext() as cx:
    cx.prec=100
    delta=D("1e-48")
    for alpha in ("0","0.5","1","1.5","2","2.5","4"):
        al=D(alpha);K=D(".3") if al==0 else D(3)
        sigma=K*(delta**al)
        x,R,w,obj=stable(delta,sigma,1,95)
        a,b,c,d=w
        assert b>0 and c==d
        xm,rm,wm,om=stable(delta,sigma,-1,95)
        assert wm==(b,a,c,d) and (xm,rm,om)==(x,R,obj)
        if al<1:
            assert abs(a*delta-D(".75"))<D("1e-10")
            assert abs(b*delta-D(".75"))<D("1e-10")
            assert abs(c*(delta**((1+al)/2))-(D(3)/(4*K)).sqrt())<D("1e-10")
            const=(D(9)/(12*K).sqrt()).ln()-2
            assert abs(obj+(3+al)/2*delta.ln()-const)<D("1e-10")
        if al==1:
            XX=2/(3+(9+48*K).sqrt())
            assert abs(x-XX)<D("1e-40")
        if al>1:
            assert abs(a*delta-D(2)/3)<D("1e-10")
            assert abs(c*delta-D(2)/3)<D("1e-10")
            assert abs(b*(delta**(2-al))-2*K/3)<D("1e-10")
    for k in [F(0),F(3,5),F(-3,5)]:
        x,y,P=sib(k)
        assert (1+k)*y*y==x and P*(1+k)==8
        # Equal parent-child angles, genuinely different cross-child limit.
    assert sib(F(3,5))[2] != sib(F(0))[2]
print("PASS:",solves,"exact full-network KKT solves;",forms,
      "exact nonoptimal score checks; 7 angular windows; 3 sibling controls")
