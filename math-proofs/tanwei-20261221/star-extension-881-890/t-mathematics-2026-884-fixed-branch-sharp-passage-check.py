"""Cold replay for #884, including actual fixed-branch controls from A406."""
from fractions import Fraction as Q
from pathlib import Path
import runpy

p=Path(__file__)
T=runpy.run_path(str(p.with_name("t-tool-2026-layer-band-drop-certificate.py")))
A=runpy.run_path(str(p.with_name("t-tool-2026-fixed-branch-adaptive-control.py")))


def main():
    kernel=actual=overs=0;bounds=[]
    for n in (1,2,3,9,19):
        for r in (Q(0),Q(1,7),Q(1,3),Q(1,2),Q(9,10)):
            eq=T["equality_vector"](n,r)
            assert sum(r**abs(j-i)*eq[j] for j in range(n) for i in (0,))==1
            for vector in (eq,tuple(Q((3*j)%7-2,3) for j in range(n))):
                a,b=T["toeplitz_cost"](vector,r)
                assert a==sum(x*y*r**abs(i-j)/2 for i,x in enumerate(vector) for j,y in enumerate(vector))
                if vector==eq:assert a==b
                kernel+=1
    for b in (2,3,5):
        q=8/(1+2*Q(1,100))
        for x in (Q(1,2),Q(51,100),Q(53,100)):
            for theta in (Q(0),Q(1,20),Q(1,7)):
                Y=x*x-theta/q
                for yc in (Q(-1,100),Q(-1,200),Q(0),Q(1,200)):
                    if Y<Q(1,4)+yc:continue
                    for h in (Q(1,100),Q(1,3),Q(1,2)):
                        Z=(1-h)**2*Y+2*h*(1-h)*x+h*h-(4*h-2*h*h)/q
                        assert Z>=Q(1,4)+yc-T["overshoot_cap"](Q(1,100),yc)
                        overs+=1
    for b,d in ((2,Q(1,100)),(3,Q(1,100)),(5,Q(1,100))):
        z,k,q,H=A["synthesize"](b,d,Q(3,2),maxdepth=8000,bits=65)
        assert z=="no"
        S=(Q(0),Q(0),Q(2),Q(2));old=None
        t=Q(1,100)
        for i,h in enumerate(H,1):
            code,S=A["_step"](b,q,h,*S,75)
            if code=="no":break
            assert code=="yes"
            x,y,l,u=S;lo=x*x-u/q-Q(1,4);hi=y*y-l/q-Q(1,4)
            if -t<=lo<=hi<=t:
                if old is None:old=(i,lo,hi)
                j,a,c=old
                P=T["band_budget"](b,d,t,Q(1,100))
                if a>hi:
                    assert c-lo<=P["slope"]*(i-j)+P["offset"]
                    actual+=1
            elif old is not None:break
    assert actual>100
    for b in (2,3,5,9):
        u=Q(1,10**7);d=u*u;eta=Q(1,1000);c=Q(b+1,2*(b-1))
        steps=0
        for j in range(-80,80):
            zl,zh=Q(j,20),Q(j+1,20)
            t=max(abs(zl),abs(zh))*u
            drop=(zh-zl)*u-T["overshoot_cap"](d,zh*u)
            steps+=T["min_steps"](b,d,t,eta,drop)
        scaled=u**3*steps
        assert 4*c<scaled<Q(4443,1000)*c
        bounds.append((b,float(scaled)))
    print("cold #884 Toeplitz",kernel,"overshoot point checks",overs,"real subblocks",actual,
          "small-window proof lower normalizations",bounds)


if __name__=="__main__":main()
