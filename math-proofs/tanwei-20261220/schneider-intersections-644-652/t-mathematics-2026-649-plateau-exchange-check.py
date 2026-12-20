"""#649 author replay: shortest exchanges and actual curved right access."""
from fractions import Fraction as Q
from random import Random
from plateau_exchange import plateau_exchange,dot,simultaneous_plateau_access
from analytic_seam_contact import rank
from transverse_level_density import level_density


def mul(v,T):
    return tuple(sum(x*T[i][j] for i,x in enumerate(v)) for j in range(len(v)))


def routes():
    rng=Random(649)
    n=0
    for d in range(3,10):
        E=[tuple(int(i==j) for i in range(d)) for j in range(d)]
        R=set(range(d-1))
        h=d-1
        for r in range(1,d):
            T=[list(e) for e in E]
            for i in range(d):
                for j in range(i+1,d):
                    T[i][j]=rng.randrange(-4,5)
            B=[mul(v,T) for v in E]
            p=B[0]
            # A shortest path with backward chords and a single terminal edge.
            A={j:([B[j+1]] if j<r-1 else [B[h]] if j==r-1 else []) +
               ([B[j-1]] if j>0 else []) for j in R}
            out=plateau_exchange(B,R,h,p,A)
            assert out["path"]==tuple(range(r))+(h,)
            assert out["radial"]==tuple(range(r,d))
            assert rank(out["basis"],d)==d
            # Close a cycle before reaching the plateau column; levels outside
            # the frozen group stay independent on the affine slice.
            A[r-1]=[B[0]]
            out=plateau_exchange(B,R,h,p,A)
            assert out["kind"]=="affine_drift" and out["frozen"]==tuple(range(r))
            assert out["other_radial"]==tuple(range(r,d-1))
            assert dot(B[h],out["direction"])==1
            assert all(dot(v,out["direction"])==0 for v in out["constraints"])
            q=tuple(a+b for a,b in zip(B[0],B[h]))
            out=plateau_exchange(B,R,h,q,A)
            assert out["kind"]=="direct_drift" and dot(q,out["direction"])>0
            n+=3
    print(f"{n} exact exchanges, frozen cycles and drift routes")


def curved():
    # Swap u1=y+x^2 and plateau u2=y+x^2/2:
    # the old level traps u2 below; the new level opens u1.
    x,y=(1,0),(0,1)
    a=plateau_exchange([y,x],[0],1,y,{0:[x]})
    assert a["kind"]=="exchange" and a["radial"]==(1,)
    for t in map(Q,[-2,-1,0,1,2]):
        ans=level_density([(1,-t)],[(t,1)],[[[2,0],[0,0]]])
        assert ans["density"]==1
        if t:
            assert -t*t+t*t/2<0 and t*t-t*t/2>0
    # No swap: s=0 frozen; solve y+x^2=0 in the frozen plane.
    x,y,s=(1,0,0),(0,1,0),(0,0,1)
    link=plateau_exchange([s,y,x],[0,1],2,s,{0:[],1:[x]})
    assert link["kind"]=="affine_drift" and link["frozen"]==(0,)
    for t in map(Q,[-2,-1,0,1,2]):
        ans=level_density([(1,-2*t,0)],[s,(2*t,1,0)],
                          [[[12*t*t,0,0],[0,0,0],[0,0,0]]])
        assert ans["density"]==2*t*t
        if t:
            assert t**4>0
    print("10 two-route actual curved level density checks")


def simultaneous():
    x,y,z,s=(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1)
    a=simultaneous_plateau_access([s,y,x,z],[0,1],{2:s,3:s},{0:[],1:[x,z]})
    assert a["kind"]=="affine_drift" and a["frozen"]==(0,)
    assert a["direction"]==(1,0,1,0)
    nope=simultaneous_plateau_access([s,y,x,z],[0,1],{2:s,3:s},{0:[x],1:[z]})
    assert nope["kind"]=="unresolved"
    for xx,zz in ((Q(1,3),Q(1,4)),(Q(-1,2),Q(4,7)),(Q(0),Q(3,5))):
        Qs=[(1,-2*xx,0,0),(0,-2*zz,1,0)]
        Ns=[s,(2*xx,1,2*zz,0)]
        Hx=[[12*xx*xx if i==j==0 else 0 for j in range(4)] for i in range(4)]
        Hz=[[12*zz*zz if i==j==2 else 0 for j in range(4)] for i in range(4)]
        assert level_density(Qs,Ns,[Hx,Hz])["density"]==6*xx*xx*zz*zz
    print("2 collective-closure routes with 3 exact two-plateau densities")


if __name__=="__main__":
    routes()
    curved()
    simultaneous()

