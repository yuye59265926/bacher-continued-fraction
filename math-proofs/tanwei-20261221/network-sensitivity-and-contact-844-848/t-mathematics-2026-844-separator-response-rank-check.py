"""Cold replay #844: full grounded Laplacian Hessian vs separator Woodbury."""
from fractions import Fraction as F
from runpy import run_path
from pathlib import Path
A=run_path(str(Path(__file__).with_name("t-tool-2026-separator-response-rank.py")))
response,sub,rank,inv,Z,mm,tr=(A[k] for k in ("response","duplicated_subdivisions","rank","inv","Z","mm","tr"))

def global_jac(b,blocks,pure):
    offset=b
    edges=[]
    for E in blocks:
        count=max(max(i,j) for i,j,w in E)+1-b
        ix=lambda i:i if i<b else offset+(i-b)
        edges.extend((ix(i),ix(j),w) for i,j,w in E)
        offset+=count
    edges+=list(pure)
    n=offset-1
    L=Z(n,n)
    cols=[]
    for i,j,w in edges:
        col=[F((k==i)-(k==j)) for k in range(1,n+1)]
        cols.append(col)
        for u,s in enumerate(col):
            for v,t in enumerate(col):
                L[u][v]+=F(w)*s*t
    T=mm(mm(cols,inv(L)),tr(cols))
    H=[[x*x for x in row] for row in T]
    J=[[-x for x in row] for row in inv(H)]
    return J,tuple(T[i][i] for i in range(len(T)))

count=0
for b in range(2,6):
    c=b*(b-1)//2
    for k in sorted({0,1,c//2,c-1,c}):
        P,B=sub(b,k)
        out=response(b,P,B)
        z=len(P[0]);j=out["jacobian"]
        assert out["free_port_rank"]==c-k
        assert rank([r[z:] for r in j[:z]])==c-k
        G,t=global_jac(b,P,B)
        assert j==[r[:2*z] for r in G[:2*z]]
        assert all(x>0 for x in t)
        count+=1

def path_pair(a,b):
    return [(0,2,1/F(a)),(2,1,1/F(b))]
P=(path_pair(9,1),path_pair(1,1),path_pair(2,2))
out=response(2,P)
J=out["jacobian"]
G,t=global_jac(2,P,())
assert J==G
assert J[0][2]>0 and J[1][2]<0
assert J[0][4]>0 and J[1][4]<0
assert J[0][1]==J[1][0]
E=(path_pair(3,1),path_pair(2,2),path_pair(2,2))
J=response(2,E)["jacobian"]
assert J[0][2]>0 and J[1][2]==0
P=(path_pair(2,2),path_pair(1,1),path_pair(2,2))
J=response(2,P)["jacobian"]
assert all(J[i][j]>0 for i in range(2) for j in range(2,6))
B=((0,1,F(1,3)),)
J=response(2,P,B)["jacobian"]
assert all(J[i][j]==0 for i in range(2) for j in range(2,6))
print("PASS:",count,"exact full Hessian comparisons and sharp ranks;",
      "path polarity / middle branch / direct-edge total screening")
