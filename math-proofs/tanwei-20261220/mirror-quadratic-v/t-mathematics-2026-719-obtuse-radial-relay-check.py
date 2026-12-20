"""Exact primal-dual and closed-form checks for the symmetric obtuse bend."""
from fractions import Fraction as F
from importlib.util import spec_from_file_location,module_from_spec
from pathlib import Path
import sys
try:
    import t_tool_2026_obtuse_radial_relay as t
except ModuleNotFoundError:
    name="t_tool_2026_obtuse_radial_relay"
    spec=spec_from_file_location(name,
        Path(__file__).with_name("t-tool-2026-obtuse-radial-relay.py"))
    t=module_from_spec(spec)
    sys.modules[name]=t
    spec.loader.exec_module(t)


def dual_check(plan,B):
    """Integrate both convex-conjugate potentials directly on the marginals."""
    P=plan.radius_pieces
    L=B[-1][1]
    t,k=plan.t,plan.k
    lam=(1-t)/2
    K=[]
    acc=F(0)
    for a,b,stay,cross,x,y in P:
        v=(y-x)/(b-a)
        K.append((a,b,x,y,acc,v))
        acc+=(x+y)*(b-a)/2
    def pol_int(c0,c1,c2,a,b):
        return c0*(b-a)+c1*(b*b-a*a)/2+c2*(b**3-a**3)/3
    E=F(0)
    G=F(0)
    for u,v,r in B:
        for a,b,x,y,f,s in K:
            l,h=max(a,u),min(b,v)
            if h>l:
                E+=r*pol_int(f-x*a+s*a*a/2,x-s*a,s/2,l,h)
            l,h=max(x,u),min(y,v)
            if h>l and s:
                # G(z)=(z-x)^2/(2s)+a*z-F(a).
                G+=r*pol_int(x*x/(2*s)-f,a-x/s,1/(2*s),l,h)
        l,h=max(K[-1][3],u),v
        if h>l:
            G+=r*pol_int(-acc,L,F(0),l,h)
    val=2*lam*(E+G)+2*t*acc
    radius2=sum(f*(b**3-a**3)/3 for a,b,f in B)
    total=4*lam*radius2+2*t*L*L-2*val
    assert total==plan.cost


def main():
    C=0
    for k in (F(0),F(1,7),F(1,2),F(3,5),F(7,8),F(99,100)):
        δ=1-k
        for t0 in (F(0),F(1,200),F(1,20),F(1,11),δ/(2+δ),F(2,7),F(3,4),F(1)):
            B=((F(0),F(1),F(1)),)
            P=t.solve(B,k,t0)
            assert P.cost==t.uniform_cost(k,t0) and P.inside+P.across==P.cost
            if t0<1:
                dual_check(P,B)
            C+=1
    for B in (((0,F(1,2),F(1,2)),(F(1,2),1,F(3,2))),
              ((0,F(1,3),F(1,5)),(F(1,3),F(2,3),F(3,5)),(F(2,3),1,F(11,5)))):
        for k in (F(0),F(2,5),F(4,5)):
            for s in (F(1,70),F(1,9),F(3,7)):
                P=t.solve(B,k,s)
                dual_check(P,B)
                C+=1
    P=t.solve(((0,1,1),),F(3,5),F(1,10))
    V=[w for w in P.radius_pieces if w[3]>0]
    assert V[0][0]==0 and V[-1][1]==F(5,9) and V[-1][-1]==F(1,3)
    assert all(w[2:4]==(F(3,5),F(2,5))for w in V)
    assert P.endpoint_cross_mass==0
    try:
        t.solve(((0,F(1,2),F(9,5)),(F(1,2),1,F(1,5))),F(4,5),F(1,10))
    except ValueError:
        pass
    else:
        raise AssertionError("a decreasing H must be rejected")
    print("PASS",C,"exact costs including rational dual equality; saturation, "
          "true mass splitting, right angle, and decreasing-H countercontrol")

if __name__=="__main__":
    main()
