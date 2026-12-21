"""Author replay #749/A272 with A269 and optional exact A271 comparison files."""
from fractions import Fraction as F
from pathlib import Path
import importlib.util
import sys

def load(name,file):
    if name not in sys.modules:
        spec=importlib.util.spec_from_file_location(name,Path(__file__).with_name(file))
        m=importlib.util.module_from_spec(spec)
        sys.modules[name]=m
        spec.loader.exec_module(m)
    return sys.modules[name]

a=load("short_spectral_certificate","t-tool-2026-short-spectral-certificate.py")
p=load("passive_rigidity","t-tool-2026-passive-rigidity.py")
r=load("optimal_modal_port","t-tool-2026-optimal-modal-port.py")


def tangent_at(b,rate):
    w=(1+b,-2*b,-1+b)
    v=tuple(rate*x for x in (1,-2,1))
    norm=sum(x*x for x in w)
    dd=2*sum(x*y for x,y in zip(w,v))
    return tuple(tuple((w[i]*v[j]+v[i]*w[j])/norm-w[i]*w[j]*dd/norm**2
                       for j in range(3)) for i in range(3))


def run():
    assert len(tuple(p.partitions(4,2)))==7
    assert len(tuple(p.partitions(5,3)))==25
    E=[(0,1,F(4,3)),(1,2,F(4,3)),(0,2,F(1,3))]
    M=a._lap(3,E)
    g=((0,),(1,2))
    z=tangent_at(F(1,3),F(-10,9))
    assert p.feasible_tangent(M,g,z)
    assert not p.feasible_tangent(M,g,tuple(tuple(2*x for x in row) for row in z))
    t=p.constant_pencil(M,g,z,F(5,16))
    assert len(t.gram)==1 and t.derivative[0][0]/t.gram[0][0]==F(25,32)
    h=p.constant_pencil(M,g,[[0]*3]*3,F(5,16))
    assert h.derivative[0][0]/h.gram[0][0]==F(35,32)
    tri=p.three_ports(2,4,F(1,100))
    assert (tri.leading,tri.hard_constant,tri.passive_constant)==(F(5,16),F(35,32),F(25,32))
    proj=p.partition_projector(3,g)
    assert p.nearest_partition(proj)[0]==0

    for N in (20,60,125,1000):
        b=F(1,3)-F(1,N)
        ts=(1-9*b*b)/(4+24*b*b)
        exact=p.three_ports(2,4,ts)
        assert exact.minimum_b_sq==b*b
        Q=r.ModalPort(3,[(i,j,w*ts) for i,j,w in E],[1,1,1])
        line=(1+b,-2*b,-1+b)
        can=Q.restricted([(1,1,1),line])
        assert can.passive
        assert can.count_above(exact.passive_factor)==0
        assert can.count_above(exact.passive_factor-F(1,10**6))==1
        # The known leading term alone does not capture the bounded gap.
        assert exact.hard_factor>exact.passive_factor
        if N==1000:
            assert abs((exact.hard_factor-exact.passive_factor)-F(5,16))<F(1,100)
        B=tuple(tuple(F(1,3)+x*y/sum(h*h for h in line) for y in line) for x in line)
        assert p.passive_test(M,ts,B)
        assert p.nearest_partition(B)[0]>0
        assert not p.passive_test(M,ts/2,B)

if __name__=="__main__":
    run()
    print("#749 / A272: rational tangent constants 35/32 and 25/32,")
    print("exact finite passive-path factor and shrinking-partition replay passed.")
