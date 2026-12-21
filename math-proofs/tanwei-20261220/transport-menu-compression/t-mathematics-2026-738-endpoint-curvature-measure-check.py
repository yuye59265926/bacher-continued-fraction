"""Replay #738 / A261 as a standalone script beside the original tool file."""
import importlib.util
from fractions import Fraction as F
from pathlib import Path
from random import Random
import sys

NAME="endpoint_curvature_measure"
if NAME not in sys.modules:
    spec=importlib.util.spec_from_file_location(
        NAME,Path(__file__).with_name("t-tool-2026-endpoint-curvature-measure.py"))
    mod=importlib.util.module_from_spec(spec)
    sys.modules[NAME]=mod
    spec.loader.exec_module(mod)
from endpoint_curvature_measure import (Geometry,CurvatureSpline,atom_lower_bound,
    compact_curvature_gap,exact_interval,pooled_contrast,symmetric_geom,verify_probe)


def direct_transport(h,a,b):
    """Independent monotone mass pairing for two explicit atomic laws."""
    i=j=0
    a,b=sorted(a),sorted(b)
    wa,wb=a[0][1],b[0][1]
    ans=F(0)
    while i<len(a) and j<len(b):
        v=min(wa,wb)
        ans+=v*h(b[j][0]-a[i][0])
        wa,wb=wa-v,wb-v
        if not wa:
            i+=1
            if i<len(a):
                wa=a[i][1]
        if not wb:
            j+=1
            if j<len(b):
                wb=b[j][1]
    return ans


def shell_formula(spl,z,t):
    def K(x):
        v=abs(z-x)
        return (max(2*t-v,F(0))-max(t-v,F(0)))/2
    ans=sum(m*K(x) for x,m in spl.hinges)
    for a,b,c in spl.slabs:
        pts=sorted({a,b}|{v for v in (z-2*t,z-t,z,z+t,z+2*t) if a<v<b})
        ans+=c*sum((v-u)*(K(u)+K(v))/2 for u,v in zip(pts,pts[1:]))
    return ans


def run():
    huber=CurvatureSpline(slabs=[(-1,1,1)])
    h=compact_curvature_gap(huber)
    assert (h.geometry.left,h.geometry.right,h.probe)==(-3,3,0)
    assert (h.endpoint_value,h.gap)==(0,1)
    assert exact_interval(huber,h.geometry)[0]==1

    hinge=CurvatureSpline(hinges=[("3/7","5/2")],affine=("4/9","-5/11"))
    h=compact_curvature_gap(hinge,"1/3")
    assert h.probe == F(3,7) and h.gap == F(5,12)
    assert exact_interval(hinge,h.geometry)[0]==h.probe_value
    assert atom_lower_bound(hinge,"3/7","1/3")==h.gap

    mixed=CurvatureSpline(hinges=[(0,3),(4,100)],slabs=[(-3,4,"1/7")])
    # z+4t is excluded; curvature there contributes exactly zero.
    assert atom_lower_bound(mixed,0,1)==1
    assert verify_probe(mixed,symmetric_geom(0,1),0).gap >=1
    assert atom_lower_bound(mixed,0,2) is None
    assert compact_curvature_gap(CurvatureSpline(affine=(1,3))) is None
    assert verify_probe(lambda x:x*x,symmetric_geom(0,1),0) is None
    assert verify_probe(lambda x:abs(x),symmetric_geom(0,1),0).gap==1

    # A strict stationary maximum inside a spline cell, not at a knot.
    c=CurvatureSpline(slabs=[(1,"3/2",2),("-1/2",0,"8/3"),("-3/2","3/2","11/3")])
    geom=Geometry(-2,1,1,"3/5",-4,4)
    v,y=exact_interval(c,geom)
    assert (v,y)==(F(2733,365),F(29,146))
    assert y not in {z+x for z in c.knots for x,w in geom.terms()}

    rng=Random(738)
    for _ in range(55):
        atoms=[(F(rng.randint(-8,8),3),F(rng.randint(1,9),7)) for _ in range(4)]
        slabs=[(F(a,3),F(a+d,3),F(c,5)) for a,d,c in (
            (rng.randint(-6,2),rng.randint(1,8),rng.randint(1,5)) for _ in range(3))]
        s=CurvatureSpline(atoms,slabs,affine=(F(2,3),F(-3,7)))
        z,t=F(rng.randint(-8,8),4),F(rng.randint(1,10),7)
        geom=symmetric_geom(z,t)
        assert pooled_contrast(s,geom,z)==shell_formula(s,z,t)
        report=compact_curvature_gap(s)
        assert exact_interval(s,report.geometry)[0]==report.probe_value
        for u in range(10):
            w=F(u,9)
            nu=((report.geometry.left,w),(report.geometry.right,1-w))
            assert direct_transport(s,report.geometry.alpha,nu)-direct_transport(
                s,report.geometry.beta,nu)<=report.endpoint_value
        random_geom=Geometry(-2,1,1,F(rng.randint(1,8),9),-4,4)
        maxval,y=exact_interval(s,random_geom)
        assert pooled_contrast(s,random_geom,y)==maxval
        assert max(pooled_contrast(s,random_geom,F(i,7)) for i in range(-28,29))<=maxval

if __name__=="__main__":
    run()
    print("#738 / A261: Huber, isolated/robust kink, affine and squared controls;")
    print("55 exact random curvature models with 550 explicit endpoint mixtures passed.")
