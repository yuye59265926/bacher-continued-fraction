"""Author replay #897. Independent dense construction for small controls."""
from fractions import Fraction as Q
from pathlib import Path
from random import Random
import runpy

A=runpy.run_path(str(Path(__file__).with_name(
    "t-tool-2026-tree-polynomial-inertia.py")))
trial=A["tree_inertia"]


def dense_inertia(A):
    A=[list(map(Q,row)) for row in A]
    P=N=0
    while A:
        j=next((i for i,row in enumerate(A) if row[i]),None)
        if j is None:
            ij=next(((i,j) for i,row in enumerate(A)
                     for j in range(i) if row[j]),None)
            if ij is None: return P,N,len(A)
            i,j=ij
            # Independent pivot route: congruence e_i <- e_i+e_j, then 1x1.
            for k in range(len(A)): A[i][k]+=A[j][k]
            for k in range(len(A)): A[k][i]+=A[k][j]
            j=i
        d=A[j][j]
        assert d
        P+=d>0; N+=d<0
        r=[i for i in range(len(A)) if i!=j]
        A=[[A[i][k]-A[i][j]*A[j][k]/d for k in r] for i in r]
    return P,N,0


def distances(E,M):
    V={u:[] for u in M}
    for u,v,w in E:
        V.setdefault(u,[]).append((v,w)); V.setdefault(v,[]).append((u,w))
    D={}
    for u in M:
        todo=[(u,None,Q(0))]
        while todo:
            v,w,d=todo.pop()
            D[u,v]=d
            todo.extend((s,v,d+c) for s,c in V[v] if s!=w)
    return D


def dense(E,M,p,shift,centered=True):
    D=distances(E,M); r=M[0]
    def P(x): return sum(c*x**j for j,c in enumerate(p))
    B=[[(P(D[r,u])+P(D[r,v])-P(D[u,v]))/2
        -shift*((u==v)+centered) for v in M[1:]] for u in M[1:]]
    return dense_inertia(B)


def compare():
    rng=Random(897420)
    count=0; widths=[]; ranks=set(); seen_stats=[0,0,0]
    for run in range(112):
        n=rng.randrange(2,18)
        E=[(i,rng.randrange(i),Q(rng.randrange(0,10),rng.randrange(1,6)))
           for i in range(1,n)]
        M=rng.sample(range(n),rng.randrange(1,n+1))
        for p in range(1,6):
            coeff=[0]+[Q(rng.randrange(-3,5),rng.randrange(1,5))
                       for _ in range(p)]
            t=Q(rng.randrange(-3,4),rng.randrange(1,6))
            for centered in (True,False):
                I,S=trial(E,M,coeff,t,centered=centered,audit=True)
                J=dense(E,M,coeff,t,centered)
                assert I==J,(E,M,coeff,t,I,J)
                assert S["max_front"]<=6*p+1
                count+=1; ranks.add(I)
                for k,key in enumerate(["two","zero","radical_rows"]):
                    seen_stats[k]+=S[key]
                widths.append(S["max_front"])
    assert all(seen_stats) and max(widths)>16
    # Same centered pencil eigenvalues when changing the chosen anchor.
    E=[(0,1,Q(1)),(0,2,Q(2)),(2,3,Q(1,3)),(2,4,Q(7,4))]
    for t in [Q(0),Q(1),Q(3,2),Q(12)]:
        i=trial(E,tuple(range(5)),(0,0,1),t)
        for a in range(1,5):
            assert trial(E,(a,*[j for j in range(5) if j!=a]),(0,0,1),t)==i
        count+=4
    return count,seen_stats,max(widths),len(ranks)


def main():
    res=compare()
    # Rank-defective path squared distances and zero-length coincident marks.
    E=[(i,i+1,Q(1,2)) for i in range(14)]
    M=range(15)
    assert trial(E,M)==(1,0,13)
    assert trial(E,M,(0,1))==(14,0,0)
    assert trial(E,M,(0,0,1),70)==(0,13,1)
    assert trial([(0,1,Q(0)),(1,2,Q(0))],range(3),(0,))==(0,0,2)
    assert trial([],["single"])==(0,0,0)
    # Genuine all-leaf two-radius tree, additive threshold exactly 1/4.
    E=[("root",i,Q(1) if i<5 else Q(1,4)) for i in range(10)]
    M=range(10)
    for t,I in [(Q(1,5),(8,1,0)),(Q(1,4),(8,0,1)),(Q(3,10),(9,0,0))]:
        assert A["additive_inertia"](E,M,t)==I
    b=A["additive_bracket"](E,M,Q(1,10**5))
    assert b[0]<=Q(1,4)<=b[1] and b[1]-b[0]<=Q(1,10**5)
    # High-degree tree no dense table, linear-size scaffold check.
    E=[("s",i,Q(1) if i<120 else Q(1,4)) for i in range(240)]
    r,S=trial(E,range(240),audit=True)
    assert r==(238,1,0) and S["fronts"]<2*len(E) and S["max_front"]<=13
    print("PASS #897: dense comparisons/anchors",res[0],
          "two/zero/retained-radical counters",res[1],"largest small front",res[2],
          "distinct inertia triples",res[3])
    print("path, coincident, single and three additive ranks passed; bracket",b)
    print("240-terminal high-degree control:",r,S)


if __name__=="__main__":
    main()
