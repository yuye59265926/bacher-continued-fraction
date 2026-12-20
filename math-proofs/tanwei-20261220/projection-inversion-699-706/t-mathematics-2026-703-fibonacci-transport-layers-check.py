"""Author exact replay #703/A226."""
from fractions import Fraction as Q
from itertools import product
from math import gcd
try:
    import t_tool_2026_fibonacci_transport_layers as T
except ModuleNotFoundError:
    from importlib.util import spec_from_file_location,module_from_spec
    from pathlib import Path
    spec=spec_from_file_location("t_tool_2026_fibonacci_transport_layers",
        Path(__file__).with_name("t-tool-2026-fibonacci-transport-layers.py"))
    T=module_from_spec(spec)
    spec.loader.exec_module(T)

def rank(A,n):
    A=[list(map(Q,v)) for v in A];m=0
    for j in range(n):
        u=next((u for u in range(m,len(A)) if A[u][j]),None)
        if u is None:continue
        A[u],A[m]=A[m],A[u]
        for u in range(m+1,len(A)):
            if A[u][j]:
                a=A[u][j]/A[m][j]
                A[u]=[x-a*y for x,y in zip(A[u],A[m])]
        m+=1
    return m

def counts(n,M):
    if n==1:
        yield (M,);return
    for i in range(M+1):
        for K in counts(n-1,M-i):
            yield (i,)+K

def main():
    forests=cuts=number=layer=cycles=0
    for n in range(3,29):
        P,R,w,G=T.fibonacci_case(n)
        S=T.fibonacci(n+2)-1
        assert sum(w)==1 and w[0]==Q(1,S) and T.gap_certificate(w,w,G)==0
        assert len(set(P))==len(set(R))==n
        assert len({x for x,y in P+R})==n
        dirs=list(T.cut_pairs(G)); assert sum(map(len,dirs))==2*n-2
        M=[]
        for j,(A,B) in enumerate(G):
            x,y=T.project(P,j),T.project(R,j)
            assert tuple(sorted(range(n),key=x.__getitem__))==T.flatten(A)
            assert tuple(sorted(range(n),key=y.__getitem__))==T.flatten(B)
            V=T.sorted_plan(w,w,x,y)
            # Strict-positive graph is a forest, with n-sum conservation verified.
            parent=list(range(2*n))
            def root(i):
                while parent[i]!=i:
                    i=parent[i]
                return i
            for i,k in product(range(n),repeat=2):
                if V[i][k]:
                    r,s=root(i),root(n+k)
                    assert r!=s
                    parent[r]=s
            assert [sum(row) for row in V]==list(w)
            assert [sum(row[k] for row in V) for k in range(n)]==list(w)
            forests+=1
            for I,J in dirs[j]:
                row=[int(i in I) for i in range(n)]+[-int(k in J) for k in range(n)]
                M.append(row)
                assert sum(V[i][k] for i,k in product(range(n),repeat=2)
                           if (i in I)!=(k in J))==0
                cuts+=1
        M+=[[1]*n+[0]*n,[0]*n+[1]*n]
        assert rank(M,2*n)==2*n
        if n<=16:
            for m in (1,S-1,S,S+1,2*S):
                assert (all((m*a).denominator==1 for a in w)) == (m%S==0)
                number+=1
    for n in (3,4,5):
        P,R,w,G=T.fibonacci_case(n)
        obj=T.coordinate_cost(P,R,w,w)
        M=3
        assert M<T.fibonacci(n+2)-1
        for m in range(1,M+1):
            for aa,bb in product(list(counts(n,m)),repeat=2):
                a,b=[Q(v,m) for v in aa],[Q(v,m) for v in bb]
                assert T.gap_certificate(a,b,G)>=Q(1,M)
                layer+=1
        # Actual unit layers with correct combined masses (one layer per i).
        cost=sum(w[i]*(P[i][0]-R[i][0])**2+
                 w[i]*(P[i][1]-R[i][1])**2+
                 w[i]*(sum(P[i])-sum(R[i]))**2 for i in range(n))
        assert cost>=obj+1
    for n in range(2,42):
        P,R=T.cycle_case(n)
        assert len(set(P))==len(set(R))==n
        assert sorted(x for x,y in P)==sorted(x for x,y in R)
        assert sorted(y for x,y in P)==sorted(y for x,y in R)
        assert all(x==i and y==(i-1)%n for i,(x,y) in enumerate(R))
        cycles+=1
    print(f"real forest blocks={forests}; true block-cut tests={cuts}; exact count-denominator checks={number}; "
          f"small uniform layer violations={layer}; two-direction cycle witnesses={cycles}")
if __name__=="__main__":
    main()
