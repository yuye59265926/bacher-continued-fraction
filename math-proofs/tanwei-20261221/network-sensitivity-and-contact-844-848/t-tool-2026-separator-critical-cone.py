"""A368: exact small separator critical-cone solver for inverse-resistance switches.
Input P block matrices, port columns and metric. States '+' free, '?' weak-open
(nonnegative derivative), '-' strictly open (frozen zero). Active-set enumeration,
not a general finite inverse optimizer. Same-directory A367 linear algebra.
"""
from pathlib import Path
from runpy import run_path
from fractions import Fraction as F

A=run_path(str(Path(__file__).with_name("t-tool-2026-separator-response-rank.py")))
Z,I,tr,mm,add,inv,dot=(A[k] for k in ("Z","I","tr","mm","add","inv","dot"))

def mv(A,v):
    return tuple(dot(r,v) for r in A)

def masks(states,cap=16):
    if any(s not in "+?-" for s in states):
        raise ValueError("states use + ? -")
    free=[i for i,s in enumerate(states) if s=="+"]
    weak=[i for i,s in enumerate(states) if s=="?"]
    if len(weak)>cap:
        raise ValueError("weak-set enumeration cap")
    for j in range(1<<len(weak)):
        yield sorted(free+[e for i,e in enumerate(weak) if (j>>i)&1])

def valid(v,g,state):
    return all((s!="+" or y==0) and
               (s!="?" or (x>=0 and y>=0 and x*y==0)) and
               (s!="-" or x==0)
               for x,y,s in zip(v,g,state))

def primal(H,k,state,cap=16):
    """Reference exact directional QP for rational SPD H."""
    k=tuple(map(F,k))
    for T in masks(state,cap):
        v=[F(0)]*len(k)
        if T:
            W=inv([[H[i][j] for j in T] for i in T])
            for j,x in zip(T,mv(W,[-k[i] for i in T])):
                v[j]=x
        g=tuple(a+b for a,b in zip(mv(H,v),k))
        if valid(v,g,state):
            return tuple(v),g
    raise ArithmeticError("no feasible active mask")

def matrix(blocks,pure,metric):
    """blocks=( (P_i, list of port columns per inside edge), ...). Pure cols follow."""
    sizes=[len(P) for P,Q in blocks]
    cols=[g for P,Q in blocks for g in Q]+list(pure)
    P=Z(len(cols),len(cols));idx=0
    for (U,Q),n in zip(blocks,sizes):
        for i in range(n):
            P[idx+i][idx:idx+n]=[F(z) for z in U[i]]
        idx+=n
    G=tr(cols)
    H=add(P,mm(mm(cols,metric),G))
    return P,G,H,idx

def dual(blocks,pure,metric,k,state,cap=16):
    """Exact port reduction: each enumerated linear system has <=2q rows."""
    blocks=tuple(blocks);pure=tuple(pure);k=tuple(map(F,k))
    P,G,H,n=matrix(blocks,pure,metric)
    q=len(metric)
    GTJ=mm(tr(G),metric)
    cuts=[];i=0
    for B,_ in blocks:
        cuts.append((i,i+len(B)));i+=len(B)
    for T in masks(state,cap):
        active=set(T)
        C=I(q);rhs=[F(0)]*q;locals=[]
        for i,j in cuts:
            E=[u for u in range(i,j) if u in active]
            if not E:
                continue
            R=inv([[P[u][v] for v in E] for u in E])
            B=mm(R,[GTJ[u] for u in E])
            f=mv(R,[-k[u] for u in E])
            Ge=[[row[u] for u in E] for row in G]
            C=add(C,mm(Ge,B))
            rhs=[a+b for a,b in zip(rhs,mv(Ge,f))]
            locals.append((E,B,f))
        U=[i for i in T if i>=n]
        Y=[row+[-G[j][u] for u in U] for j,row in enumerate(C)]
        Y.extend(GTJ[u]+[F(0)]*len(U) for u in U)
        rr=rhs+[-k[u] for u in U]
        ans=mv(inv(Y),rr)
        lam=ans[:q]
        v=[F(0)]*len(k)
        for E,B,f in locals:
            for e,y,z in zip(E,f,mv(B,lam)):
                v[e]=y-z
        for u,x in zip(U,ans[q:]):
            v[u]=x
        res=tuple(a+b for a,b in zip(mv(H,v),k))
        if valid(v,res,state):
            assert mv(G,v)==lam
            return tuple(v),res,lam,len(Y)
    raise ArithmeticError("no feasible separator mask")

def sym_metric(X):
    n=len(X)
    basis=[]
    for i in range(n):
        for j in range(i,n):
            M=Z(n,n);M[i][j]=M[j][i]=1
            basis.append(mm(X,M))
    return [[sum(A[i][j]*B[j][i] for i in range(n) for j in range(n))
             for B in basis] for A in basis]

def suppressor():
    """5-vertex real network: (0-u-1),(0-v-2) at weights 2, pure 1-2 at 1/10.
    Pure 0-1 and 0-2 are weak zeros. Order: 4 path edges, positive pure, two weak pure.
    """
    X=[[F(11,12),F(1,12)],[F(1,12),F(11,12)]]
    P=[[F(17,96),F(-5,96)],[F(-5,96),F(17,96)]]
    blocks=((P,((F(1,4),0,0),)*2),(P,((0,0,F(1,4)),)*2))
    pure=((1,-1,1),(1,0,0),(0,0,1))
    return blocks,pure,sym_metric(X),"+++++??"

def boundary_schur(H,active,weak):
    A=[[H[i][j] for j in active] for i in active]
    B=[[H[i][j] for j in weak] for i in active]
    D=[[H[i][j] for j in weak] for i in weak]
    return add(D,mm(mm(tr(B),inv(A)),B),-1)

if __name__=="__main__":
    E,W,J,state=suppressor()
    _,_,H=matrix(E,W,J)
    M=boundary_schur(H,range(5),(5,6))
    print("pure-edge Schur responses",M)
    eps=-M[1][0]/(2*M[0][0])
    print("a weak edge opens/enters despite its own target increase", eps,
          dual(E,W,J,(0,0,0,0,0,-1,eps),state)[0])
