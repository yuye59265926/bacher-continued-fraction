"""Author cold replay #881. A404 plus A403 for fixed-ratio cross-checks."""
from fractions import Fraction as Q
from math import sqrt
from pathlib import Path
import runpy
p=Path(__file__)
A=runpy.run_path(str(p.with_name("t-tool-2026-uniform-tree-crossover.py")))
B=runpy.run_path(str(p.with_name("t-tool-2026-normalized-tree-bottleneck.py")))


def proposal(b,r,H):
    """FLOAT SUGGESTIONS ONLY; no assertions or certificates use these states."""
    t,m,bt,C,F=map(float,A["parameters"](b,r));r=float(r)
    l,u=1.,C
    for j in range(39):
        q=(l+u)/2;x=0.;h=1.;z=1/(b*r)
        for k in range(H):
            d=((1-h)*x+h)**2-h*(C/m-F*(h-t)*(1-z))/q
            if d<0: l=q;break
            x=sqrt(d);h=r*h/(1+r*h);z/=b*r
        else:u=q
    return Q(round(10**9*(l+u)/2),10**9)


def main():
    small=layers=0;values={}
    for r in (Q(1),Q(101,100),Q(11,10),Q(3,2),Q(2),Q(5)):
        for H in (1,2,7,17):
            L,U=A["clock"](r,H);s=Q(0);clock=Q(0)
            for j in range(H):
                a=r**j;s+=a;clock+=a/s
            assert L<=clock<=U and U-L<Q(1,1<<60)
            x,y=A["bracket"](2,r,H,Q(1,1<<24))
            a,b=B["bracket"](2,r,H,Q(1,1<<24))
            assert max(x,a)<=min(y,b)
            small+=1
    windows=[]
    for m in (4,8,16):
        H=m**3
        for label,r in (("unit",Q(1)),("log",1+Q(H.bit_length()-1,H)),
                        ("cube",1/(1-Q(2,m*m))),("fast",1+Q(1,m))):
            u=proposal(2,r,H)
            q0,q1=u-Q(1,10**8),u+Q(1,10**8)
            assert A["trial"](2,r,H,q0)[0]=="no" and A["trial"](2,r,H,q1)[0]=="yes"
            L,U=A["squared_gap_over_pi_sq"](2,r,H,(q0,q1))
            assert 0<L<=U<12 and U-L<Q(1,1000)
            if H>=512 and label in ("log","cube","fast"):assert L>9
            values[H,label]=(q0,q1)
            windows.append((H,label,round(float(L),7)))
            layers+=H
    x0,x1=values[4096,"cube"]
    assert x0>values[4096,"unit"][1] and x0>values[4096,"fast"][1]
    # At identical base b, tune between two unbalanced scales on the same depth.
    H=16**3
    for c in (Q(1,2),Q(4)):
        r=1/(1-c/16**2);q=x0-Q(1,10**6)
        assert A["trial"](2,r,H,q)[0]=="yes"
    print("cold #881 small cross-checks",small,"crossover windows",len(windows),
          "total depths",layers,"finite tuned-scale controls",4)
    print("certified scaled lower endpoints, rounded:",windows)


if __name__=="__main__":main()
