"""Author replay #901. A424 standalone; crosschecks A420/A421/A423."""
from fractions import Fraction as Q
from pathlib import Path
from random import Random
import runpy

h=Path(__file__).parent
F=runpy.run_path(str(h/"t-tool-2026-tree-mixed-padding-frontier.py"))
I=runpy.run_path(str(h/"t-tool-2026-tree-polynomial-inertia.py"))
G=runpy.run_path(str(h/"t-tool-2026-cailliez-cut-moments.py"))
P=runpy.run_path(str(h/"t-tool-2026-shape-bernstein-copositive.py"))
front=F["frontier"]


def formula_checks():
    n=0
    for m in range(4,151):
        for c in (Q(0),Q(1,7),Q(3,2),Q(m,3),Q(m-3,2),Q(m,2)+4):
            values={p:2*(p-2*(c+1))*Q(m-p,m) for p in range(1,m)}
            L=max(Q(0),max(values.values()))
            p0,ps=F["star_candidates"](m,c)
            assert p0==L and all(values[p]==L for p in ps)
            assert all(p in ps for p in values if values[p]==L)
            raw=front(m,c)
            sharp=front(m,c,refine=True)
            assert raw["lower"]==L<=sharp["upper"]<=raw["upper"]
            assert sharp["exact"]==(sharp["upper"]==L)
            if c==0 and (m==4 or m>=7):
                assert raw["exact"] and L==Q(2*((m-2)**2//4),m)
            if m>=32:
                assert F["linear_cutoff_bracket"](m)==(Q(m-3,2),Q(m-1,2)+Q(4*m,m-1))
            n+=1
    return n


def witnesses():
    rng=Random(901424); n=0
    for _ in range(200):
        m=rng.randrange(4,22)
        E=[(i,rng.randrange(i),Q(rng.randrange(1,8),rng.randrange(1,9)))
           for i in range(1,m)]
        z={i:Q(rng.randrange(-3,4),rng.randrange(1,8)) for i in range(m)}
        z[0]=-sum(z[i] for i in range(1,m))
        if not any(z.values()): z[0],z[1]=Q(1),Q(-1)
        M=G["cut_moments"](E,z)
        R,S=M["radius"],M["S"]; y=M["Y"]/(R*S); e=M["E"]/(R*S*S)
        a=G["witness_value"](M,0)/(R*R*S*S)
        nn=M["norm2"]/(S*S)
        assert M["V"]<=Q(m,2)*R*R*M["E"]
        assert a<=F["linear_form_upper"](m,M["p"],e,y)
        for c in (0,Q(1,3),Q(7,2)):
            f=front(m,c)
            b=f["upper"]
            assert a-4*c*e-b*nn<=0
        if n<16:
            l=front(m,0)["upper"]
            assert I["tree_inertia"](E,range(m),shift=-(l*R*R)/2)[1]==0
        n+=1
    return n


def stars():
    for m,c in ((7,0),(8,Q(1,4)),(10,Q(1,2)),(15,0),(40,Q(1,7)),(80,Q(15))):
        b,ps=F["star_candidates"](m,c); p=ps[0]; q=m-p
        E0=[("r",i,Q(1) if i<p else Q(0)) for i in range(m)]
        z={i:(Q(1,p) if i<p else Q(-1,q)) for i in range(m)}
        M=G["cut_moments"](E0,z)
        assert G["witness_value"](M,0)-4*c*M["E"]-b*M["norm2"]==0
        assert I["tree_inertia"](E0,range(m),(0,2*c,1),-b/2)==(m-2,0,1)
        eps=Q(1,10**6);d=Q(1,1000)
        E1=[("r",i,Q(1) if i<p else eps) for i in range(m)]
        U=G["cut_moments"](E1,z)
        assert G["witness_value"](U,0)-4*c*U["E"]-(b-d)*U["norm2"]>0
    for m in (8,32,70,130):
        ell,_=F["linear_cutoff_bracket"](m)
        assert F["star_candidates"](m,ell)[0]==0
        assert F["star_candidates"](m,ell-Q(1,100))[0]>0


def four_lingoes():
    def mixed(u,v):
        def data(x):
            a,b,d,t=x
            return (a-t,b+t,d+t),((0,a+b,a+d),(a+b,0,b+d),(a+d,b+d,0))
        r,A=data(u);s,B=data(v)
        k=[x*y for x,y in zip(r,s)]
        return [[(k[i]+k[j]-A[i][j]*B[i][j])/2+Q(1+(i==j),4)
                 for j in range(3)] for i in range(3)]
    cert=P["cover"](P["TRIPOD"],mixed,((0,1,2),),16)
    assert cert=={"status":"complete","counts":((167,84,8),(125,63,8),(31,16,5)),
                  "mixed_controls":297,"zero_diagonals":((1,1,1,0),)}
    return cert


def main():
    a=formula_checks(); w=witnesses(); stars(); quad=four_lingoes()
    print("PASS #901:",a,"rational frontier/direct maximizations;",w,
          "tree cut-flow checks, 16 inertia comparisons, 6 exact stars, 4 pure intercepts.")
    print("Four-marked Lingoes:",quad)


if __name__=="__main__":
    main()
