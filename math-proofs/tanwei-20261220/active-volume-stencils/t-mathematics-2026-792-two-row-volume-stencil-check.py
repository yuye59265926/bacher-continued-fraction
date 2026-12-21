"""Cold author replay #792/A315.

Use next to A315 and t-tool-2026-active-volume-polarization.py (A313).
Standard library only. A313 provides an independent true zonal volume simulator.
"""
from pathlib import Path
from fractions import Fraction as F
from random import Random
from math import cos,pi
import runpy

if "rational_plan" not in globals():
    globals().update({k:v for k,v in runpy.run_path(str(Path(__file__).with_name(
        "t-tool-2026-two-row-volume-stencil.py"))).items() if not k.startswith("__")})
if "a313" not in globals():
    a313=runpy.run_path(str(Path(__file__).with_name(
        "t-tool-2026-active-volume-polarization.py")))


def line_product(lines):
    p={(0,0):F(1)}
    for a,b,c in lines:
        q={}
        for (i,j),v in p.items():
            for (k,l),z in (((1,0),a),((0,1),b),((0,0),c)):
                q[i+k,j+l]=q.get((i+k,j+l),0)+v*z
        p={k:v for k,v in q.items() if v}
    return p


def true_profiles(d,f,g,op):
    Z=a313["zonal_volume"]
    plus=a313["plus"]
    scale=a313["scale"]
    vals=[];known=[]
    for t,s,w in rational_plan(d-1)["nodes_weights"]:
        mask=plus((t,),scale(g,s))
        body=plus(plus((1,),f),mask)
        vals.append(Z(body,d,op))
        known.append(Z(mask,d,op))
    return vals,known


def exact_jacobian(d,e,mu,op):
    plus,scale,times,deriv=(a313[k] for k in ("plus","scale","times","deriv"))
    h=(1-e/d,F(0),e)
    g=(F(0),)*(2*d)+(mu,)
    def transverse(p):
        return plus(p,scale(times((0,1),deriv(p)),-1))
    def meridian(p):
        return plus(transverse(p),times((1,0,-1),deriv(deriv(p))))
    H={(0,0):h,(1,0):(F(1),),(0,1):g}
    T={(0,0):transverse(h),(1,0):(F(1),),(0,1):transverse(g)}
    R={(0,0):meridian(h),(1,0):(F(1),),(0,1):meridian(g)}
    P={(0,0):(F(d),)}
    for Fct in ([H]*(d-1) if op=="radial" else [T]*(d-2)+[R]):
        Q={}
        for (i,j),v in P.items():
            for (k,l),w in Fct.items():
                ij=i+k,j+l
                Q[ij]=plus(Q.get(ij,()),times(v,w))
        P=Q
    return P


def run():
    mon=0
    for d in range(2,14):
        D=d-1
        W=rational_plan(D)
        assert len(W["nodes_weights"])==2*D
        for a in range(D+1):
            for b in range(D+1-a):
                assert sum(w*t**a*s**b for t,s,w in W["nodes_weights"])==int((a,b)==(D-1,1))
                mon+=1
        assert cheb_shifted(D-1)[-1]==theoretical_gain(D)
        Wstar=ideal_plan(D)
        assert sum(abs(w) for t,s,w in Wstar["nodes_weights"])==theoretical_gain(D)
        alternating=sum(float(w)*s*cos((D-1)*j*pi/max(1,D-1))
                        for j in range(D) for t,s,w in Wstar["nodes_weights"][2*j:2*j+2])
        assert abs(alternating/theoretical_gain(D)-1)<1e-14
    R=Random(792)
    witness=0
    for D in range(1,10):
        for M in range(2*D):
            for b in (1,3,6,19):
                pts=[(1+F(R.randrange(0,37),36),-1+F(2*R.randrange(b),b))
                     for j in range(M)]
                lines=witness_lines(D,pts)
                assert len(lines)==D and all(eval_witness(lines,t,s)==0 for t,s in pts)
                P=line_product(lines)
                assert P.get((D,0),0)==0 and P[D-1,1]==1
                witness+=1
    tr=0
    for d in range(2,8):
        for j in range(3):
            f=(F(-j,1900*d),F(0),F(j,1900))
            g=(F(j+1,3100),F(0),F(-1,3100))
            for op in ("radial","minkowski"):
                V,B=true_profiles(d,f,g,op)
                old=a313["extract_mixed"](d,a313["exact_table"](d,f,g,op))
                assert extract_exact(d-1,V,B)==old
                tr+=1
    rank=0
    for d in range(2,10):
        epsilon=F(1,64*d**4);mu=epsilon
        leads=zonal_rank_leads(d,epsilon,mu)
        assert len({r[0] for r in leads.values()})==len(leads)
        for op,k in (("radial",1),("minkowski",2)):
            J=exact_jacobian(d,epsilon,mu,op)
            for ij,ref in leads.items():
                p=J[ij]
                assert len(p)-1==ref[0] and p[-1]==ref[k] and p[-1]!=0
                rank+=1
    print(f"PASS #792/A315: {mon} exact stencil moments, {witness} "
          f"constructive trace witnesses, {tr} exact true-volume comparisons "
          f"with the prior grid, {rank} exact local physical rank pivots.")

if __name__=="__main__":
    run()
