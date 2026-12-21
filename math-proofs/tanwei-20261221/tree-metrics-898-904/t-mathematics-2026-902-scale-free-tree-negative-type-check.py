"""Author replay #902. A425 only; all numerical certificate signs exact."""
from fractions import Fraction as Q
from pathlib import Path
from random import Random
import runpy

A=runpy.run_path(str(Path(__file__).with_name("t-tool-2026-tree-riesz-path-window.py")))
W=A["witness"]


def arithmetic():
    rng=Random(902425)
    for _ in range(245):
        x=Q(rng.randrange(0,120),rng.randrange(1,23))
        q=1+Q(rng.randrange(1,19),22)
        u,v=q.numerator,q.denominator
        lo,hi=A["power_interval"](x,q,36)
        assert lo**v<=x**u<=hi**v and hi-lo<=Q(1,1<<36)
    a,b=A["sine_factor"](Q(4,3))
    assert a<Q(1,2)<b
    a,b=A["sine_factor"](Q(3,2))
    assert a*a<Q(1,2)<b*b
    a,b=A["pi_interval"](42)
    assert Q(333,106)<a<b<Q(355,113)


def trees():
    rng=Random(9022425); carry=0; overlaps=0
    for _ in range(120):
        n=rng.randrange(4,17)
        E=[(i,rng.randrange(i),Q(rng.randrange(1,10),rng.randrange(1,7)))
           for i in range(1,n)]
        M=rng.sample(range(n),rng.randrange(3,n+1))
        z={i:Q(rng.randrange(-4,5),rng.randrange(1,9)) for i in M}
        z[M[0]]=-sum(z[i] for i in M[1:])
        if not any(z.values()): z[M[0]],z[M[1]]=Q(1),Q(-1)
        q=1+Q(1,3*(len(M)-2))
        S=W(E,z,q,bits=40,direct=True)
        assert S["direct"][0]<=S["direct"][1]<0 and S["upper"]<0
        assert S["direct"][0]<=S["upper"]
        assert S["sine_upper"]*A["graph_ratio"](S["path_data"])<1
        carry+=sum(len(p)>1 for p in S["path_data"]["paths"])
        V=W(E,z,q,bits=40,root=M[-1],direct=True)
        assert V["direct"]==S["direct"] and V["upper"]<0
        overlaps+=len(S["path_data"]["interaction"])
    assert carry>0 and overlaps>0
    return carry,overlaps


def controls():
    for m,q in [(4,Q(8,5)),(5,Q(3,2)),(8,Q(5,4))]:
        E=[("r",i,Q(1)) for i in range(m-1)]
        z={i:Q(1,m-1) for i in range(m-1)};z["r"]=-1
        S=W(E,z,q,direct=True)
        assert S["direct"][0]>0
    # Highly disparate lengths, no scaled-diameter condition in the theorem.
    n=9;z={i:Q(1,n) for i in range(n)};z["r"]=-1
    E=[("r",i,Q(10)**(2*i-8)) for i in range(n)]
    S=W(E,z,Q(6,5),bits=85,direct=True)
    assert S["upper"]<0 and S["direct"][1]<0
    # Nine marks, but a single sign path: witness certified at q=1.9.
    E=[(i-1,i,Q(1)) for i in range(1,9)]
    z={i:Q(1,8) if i else -1 for i in range(9)}
    S=W(E,z,Q(19,10),direct=True)
    assert len(S["path_data"]["paths"])==1 and not S["path_data"]["interaction"]
    a,b=S["energy"][0];lo,hi=S["direct"]
    assert S["upper"]<0 and max(-b,lo)<=min(-a,hi)
    # Same-ray sign change gives comparable-path opposite-sign interaction.
    E=[(0,1,Q(1)),(1,2,Q(1))]
    z={0:-1,1:2,2:-1}
    S=W(E,z,Q(3,2),direct=True)
    assert S["path_data"]["interaction"]==((0,1),)
    assert S["upper"]<0 and S["direct"][1]<0


def near_tree_counter():
    q=Q(101,100);d=Q(1,10000)
    # Rectangle cross lengths 1 and 1+d, cherry-tree baseline all cross 1.
    a=A["power_interval"](1+d,q,65)
    b=A["power_interval"](d,q,65)
    assert a[0]-1-b[1]>0
    # Triangle inequality follows from the two classes of isosceles-ish triangles.
    D=[[0,d,1+d,1],[d,0,1,1+d],[1+d,1,0,d],[1,1+d,d,0]]
    assert all(D[i][j]<=D[i][h]+D[h][j] for i in range(4)
               for j in range(4) for h in range(4))


def main():
    arithmetic()
    carry,over=trees()
    controls(); near_tree_counter()
    print("PASS #902: 245 exact power brackets; exact sine/Machin checks;",
          "240 rooted tree test witnesses,",carry,"nontrivial radial paths and",
          over,"positive interactions in first roots;",
          "three true star failures, three structured positive controls, near-tree failure.")


if __name__=="__main__":
    main()
