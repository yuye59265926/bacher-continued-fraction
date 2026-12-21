"""A428 author cold replay; standard library; needs A427 alongside."""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from random import Random
from runpy import run_path

path=Path(__file__)
A=run_path(str(path.with_name("t-tool-2026-diameter-capped-tree-padding.py")))
B=run_path(str(path.with_name("t-tool-2026-tree-transport-dipoles.py")))
star,bound,pair,compress,three,anchored=(A[k] for k in (
    "count_star","frontier","pair_squared_comparison","compressed_squared_cross",
    "balanced_three_square_cap","anchored_threshold"))
td,gate,km=(B[k] for k in ("tree_dipoles","pair_gate","kernel_matrix"))


def dense(D,z,c=0,b=0):
    return sum(z[i]*z[j]*(x*x+2*c*x+b) for (i,j),x in D.items() if i!=j)


def trees():
    r=Random(905428)
    quartet_count=midpoint_count=two_count=0
    for m in (4,5,6,8,12):
        for iteration in range(36):
            V=m+r.randrange(1,8)
            edges=[(i,r.randrange(i),F(r.randrange(1,25),r.randrange(1,10)))
                   for i in range(1,V)]
            X=r.sample(range(V),m)
            p=m//2 if iteration%2 else m-2
            a=[r.randrange(1,7) for _ in range(p)]
            f=[r.randrange(1,7) for _ in range(m-p)]
            z=dict(zip(X,[F(w,sum(a)) for w in a]+[F(-w,sum(f)) for w in f]))
            W,D=td(edges,z)
            U,V=max(combinations(X,2),key=lambda ij:D[ij])
            R=D[U,V]/2
            D={k:x/R for k,x in D.items()}
            assert max(D.values())==2
            c=F(m-3,2)
            K=km(D,W,lambda t:t*t+2*c*t)
            assert dense(D,z,c)==2*sum(W[i][2]*W[j][2]*K[i][j]
                                       for i,j in product(range(len(W)),repeat=2))
            assert dense(D,z,c)<0 # all this sample uses both signs >=2
            for i,j in combinations(range(len(W)),2):
                g,h,a0,a1,b0,b1=gate(D,W[i],W[j])
                if K[i][j]>0:
                    x,y=abs(a0-a1),abs(b0-b1)
                    L,M=D[W[i][:2]],D[W[j][:2]]
                    assert x+y<=2 and 0<K[i][j]<=x*y
                    lo,hi=pair(x,y,L,M,c,F(4,11),F(3,11))
                    assert lo<=hi
                    quartet_count+=1
            if m in (4,5,6):
                assert dense(D,z,0,star(m,0))<0
            if m==5:
                for c in (F(0),F(1,10),F(1,4),F(1,2),F(7,10),F(1)):
                    assert bound(m,c)==(max(F(0),F(4,5)*(1-c)),)*2
                    assert dense(D,z,c,bound(m,c)[0])<0
            neg=[i for i,v in z.items() if v<0]
            pos=[i for i,v in z.items() if v>0]
            if len(neg)==2:
                u,v=neg
                L=D[u,v]
                slack,radial=F(0),F(0)
                for x in pos:
                    t=(L+D[x,u]-D[x,v])/2
                    h=(D[x,u]+D[x,v]-L)/2
                    true,avg,gap,o=compress(L,t,h,-z[v])
                    assert true==avg+gap and gap>=0
                    slack+=z[x]*gap
                    radial+=z[x]*(h+abs(t-o))**2
                q0=sum(z[i]*z[j]*D[i,j]**2 for i,j in product(pos,repeat=2))-2*radial
                assert dense(D,z)==q0-2*slack
                two_count+=1
            if m==6 and len(pos)==len(neg)==3:
                radius={x:max(D[x,U],D[x,V])-1 for x in X}
                assert all(0<=s<=1 for s in radius.values())
                mu=sum(z[x]*radius[x] for x in pos)
                nu=-sum(z[x]*radius[x] for x in neg)
                assert dense(D,z)<=three(mu,nu)<F(8,9)
                midpoint_count+=1
    return quartet_count,two_count,midpoint_count


def scalar_checks():
    n=0
    for x,y,c,B,G in product([F(i,7) for i in range(15)], 
                             [F(j,5) for j in range(11)],
                             [F(0),F(1,3),F(3,2)],
                             [F(0),F(4,7)],
                             [F(0),F(3,11),F(5,2)]):
        if x+y<=2:
            lo,hi=pair(x,y,x,y,c,B,G)
            assert lo<=hi
            n+=1
    for i,j in product(range(51),repeat=2):
        assert three(F(i,50),F(j,50))<F(8,9)
    f=0
    for m in range(4,25):
        for j in range(161):
            c=F(j,11)
            lo,hi=bound(m,c)
            assert lo<=hi
            alt=max([F(0)]+[2*(p-2-2*c)*(m-p)/m for p in range(1,m)])
            assert lo==alt
            if m<=5 or c>=F(m-3,2) or c==0:
                assert lo==hi
            f+=1
    return n,f


def explicit():
    # Real equality/necessity at the linear axis (all marked).
    for m in range(4,18):
        z={0:1,**{i:-F(1,m-1) for i in range(1,m)}}
        W,D=td([(0,i,1) for i in range(1,m)],z)
        c=F(m-3,2)
        assert dense(D,z,c)==0 and dense(D,z,c-F(1,100))>0
    # A true shared-segment three-mark model with positive interaction,
    # while the sum of ACTUAL transport lengths exceeds the diameter.
    E=[(0,4,F(1,4)),(4,1,F(3,4)),(4,2,F(3,4))]
    W,D=td(E,{0:-2,1:1,2:1})
    R=max(D.values())/2
    D={k:x/R for k,x in D.items()}
    assert sum(D[a,b] for a,b,_ in W)>2
    g,h,a,b,c,d=gate(D,*W)
    assert abs(a-b)+abs(c-d)==2 and h>0
    assert km(D,W,lambda x:x*x)[0][1]>0
    # A center-star attains the m=5 frontier, with exact low/high
    # rational controls around the Cailliez intersection.
    z={0:-1,**{i:F(1,4) for i in range(1,5)}}
    W,D=td([(0,i,1) for i in range(1,5)],z)
    for j in range(19):
        c=F(j,18)
        assert dense(D,z,c,F(4,5)*(1-c))==0
    for c,sign in ((F(5797,10000),1),(F(5799,10000),-1)):
        assert sign*dense(D,z,c,c*c)>0
    # Six true leaves: four unit arms, two very short. All directions
    # safe at b=4/3, chosen witness tends to equality from one side.
    prior=None
    for q in (16,64,256,1024):
        z={**{i:F(1,4) for i in range(1,5)},5:F(-1,2),6:F(-1,2)}
        W,D=td([(0,i,1 if i<5 else F(1,q)) for i in range(1,7)],z)
        ratio=dense(D,z)/sum(x*x for x in z.values())
        assert ratio<F(4,3)
        if prior is not None:
            assert ratio>prior
        prior=ratio
    assert prior>F(132,100)
    # Compressing three atoms on a true tripod can destroy the squared Q.
    z={0:1,1:F(-1,3),2:F(-1,3),3:F(-1,3)}
    W,D=td([(0,i,1) for i in range(1,4)],z)
    assert dense(D,z)==F(2,3)
    # Non-tree four-cycle distances, d^1 term exactly zero on this vector.
    D={(i,j):min(abs(i-j),4-abs(i-j)) for i,j in product(range(4),repeat=2)}
    z={0:1,1:-1,2:1,3:-1}
    for c in (0,1,100):
        assert dense(D,z,c)==8


def main():
    q,t,m=trees()
    n,f=scalar_checks()
    explicit()
    print("True-tree witnesses 180; positive quartet caps",q,
          "two-atom compressions",t,"six-point 3+3 radial caps",m)
    print("Scalar pair cases",n,"mean-depth pairs 2601; frontier comparisons",f)
    print("Pure, five-point exact, six-leaf convergence, long dipoles,",
          "three-atom and four-cycle controls passed.")


if __name__=="__main__":
    main()
