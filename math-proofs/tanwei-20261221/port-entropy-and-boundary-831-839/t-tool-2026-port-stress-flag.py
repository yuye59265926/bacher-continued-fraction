"""A360: exact stress flags and constructive trials for a fixed multiport boundary.
Input: first n points internal, rest boundary; edges=(start,end,target).
Coordinates and targets are rational. Every edge must touch an interior point.
Dependency: A359 t-tool-2026-collective-port-face.py in same directory
(only face, dot, lin; the A358 optimizer dependency is not called here).
The flag uses exponential exact face enumeration, not a finite-fit optimizer.
"""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

def _helpers():
    u=run_path(str(Path(__file__).with_name("t-tool-2026-collective-port-face.py")))
    return tuple(u[name] for name in ("face","dot","lin"))

def data(n,points,edges):
    P=tuple(tuple(map(F,v)) for v in points)
    edges=tuple((a,b,F(l)) for a,b,l in edges)
    if not 0<n<len(P) or not P[0] or any(len(v)!=len(P[0]) for v in P):
        raise ValueError("need internal and boundary points in equal dimension")
    if any(not 0<=a<len(P) or not 0<=b<len(P) or a==b or min(a,b)>=n or l<=0
           for a,b,l in edges):
        raise ValueError("edges must touch inside, distinct endpoints, positive targets")
    if len({tuple(sorted((a,b))) for a,b,l in edges})!=len(edges):
        raise ValueError("simple graph required")
    B=tuple(tuple(F((a==i)-(b==i)) for i in range(n)) for a,b,_ in edges)
    U=tuple(tuple(x-y for x,y in zip(P[a],P[b])) for a,b,_ in edges)
    s=tuple(l-sum(z*z for z in u) for (_,_,l),u in zip(edges,U))
    if any(x<0 for x in s):
        raise ValueError("not a weak extension")
    return P,edges,B,U,s

def independent(B,v,dot,lin):
    C=B+[v]
    return lin([[dot(x,y) for x in C] for y in C],[0]*len(C)) is not None

def residual(B,v,dot,lin):
    if not B:
        return v
    a=lin([[dot(x,y) for x in B] for y in B],[dot(v,y) for y in B])
    return tuple(w-sum(c*x[j] for c,x in zip(a,B)) for j,w in enumerate(v))

def stress_flag(n,points,edges):
    """Returns ranks, levels with kernel witnesses, edge/eigen exponents, slope."""
    _,edges,B,U,slack=data(n,points,edges)
    face,dot,lin=_helpers()
    full=[]
    for b in B:
        if independent(full,b,dot,lin):
            full.append(b)
    if len(full)!=n:
        raise ValueError("some internal component is not anchored")
    todo=tuple(i for i,s in enumerate(slack) if s==0)
    inside=[]
    levels=[]
    eig=[]
    edge=[F(0)]*len(edges)
    stall=None
    while todo:
        Fcol=tuple(tuple(x*y for x in residual(inside,B[i],dot,lin) for y in U[i])
                   for i in todo)
        I,J,alpha,_,sep=face(Fcol)
        if not I:
            stall=(todo,sep)
            break
        sv=tuple(todo[i] for i in I)
        prev=len(inside)
        power=F(1,1<<len(levels))
        for i in sv:
            edge[i]=power
            if independent(inside,B[i],dot,lin):
                inside.append(B[i])
        eig.extend([power]*(len(inside)-prev))
        levels.append(dict(edges=sv, support=tuple(alpha[i] for i in I),
                           rank=len(inside), separating=sep, remaining=tuple(todo[j] for j in J),
                           span_basis=tuple(inside)))
        todo=tuple(todo[j] for j in J)
    eig+= [F(0)]*(n-len(eig))
    return dict(levels=tuple(levels), edge=tuple(edge), eigen=tuple(eig),
                slope=sum(eig,F(0)), tight_stall=stall)

def evaluate(n,points,edges,w,strict_points=None,delta=0):
    """Exact (det D, penalty) using equilibrium residuals in one or two embeddings."""
    _,edges,B,U,slack=data(n,points,edges)
    _,dot,lin=_helpers()
    w=tuple(map(F,w));delta=F(delta)
    if len(w)!=len(B) or any(x<0 for x in w) or not 0<=delta<=1:
        raise ValueError("bad weights or delta")
    D=[[sum(weight*b[i]*b[j] for weight,b in zip(w,B)) for j in range(n)] for i in range(n)]
    M=[r[:] for r in D];det=F(1)
    for k in range(n):
        a=M[k][k]
        if a<=0:
            raise ValueError("Dirichlet matrix not positive definite")
        det*=a
        for i in range(k+1,n):
            t=M[i][k]/a
            M[i]=[x-t*y for x,y in zip(M[i],M[k])]
    def loss(U,s):
        G=[tuple(sum(t*b[i]*u[k] for t,b,u in zip(w,B,U)) for i in range(n))
           for k in range(len(U[0]))]
        return dot(s,w)+sum(dot(v,lin(D,v)) for v in G)
    m0=loss(U,slack)
    if strict_points is None:
        m1=sum(v*l for v,(_,_,l) in zip(w,edges))
    else:
        *_,U1,s1=data(n,strict_points,edges)
        if min(s1)<=0:
            raise ValueError("strict trial is not strictly feasible")
        m1=loss(U1,s1)
    return det,(1-delta)*m0+delta*m1

def dyadic_trial(flag, bits=12):
    """Return rational delta and true trial weights with each rank at its scale."""
    if not isinstance(bits,int) or bits<=0:
        raise ValueError("need a positive integer bits")
    h=max(0,len(flag["levels"])-1)
    exp=bits<<h
    delta=F(1,1<<exp)
    w=[F(1)]*len(flag["edge"])
    for i,layer in enumerate(flag["levels"]):
        for e,q in zip(layer["edges"],layer["support"]):
            w[e]+=(1<<(exp>>i))*q
    return delta,tuple(w)

def square_example(extra=False):
    """4-cycle with five boundary leaves, Gram positive at limit.
    Optional fifth internal vertex has an unbalanced tight edge that stalls."""
    n=5 if extra else 4
    P=[(0,0,0,0,0),(0,1,0,0,0),(0,0,1,0,0),(0,1,1,1,0)]
    if extra:
        P.append((0,0,0,0,0))
    P+=[(-1,0,0,0,0),(1,0,0,0,0),(0,2,0,0,0),(0,0,2,0,0),(0,2,2,3,0)]
    es=[(0,n,1),(0,n+1,1),(0,1,1),(1,n+2,1),(0,2,1),(2,n+3,1),
        (1,3,2),(2,3,2),(3,n+4,6)]
    if extra:
        P.append((0,0,0,0,1))
        es+=[(4,n+5,1),(0,4,3)]
    return n,tuple(P),tuple(es)

if __name__=="__main__":
    a=square_example(True)
    f=stress_flag(*a)
    print("ranks",[x["rank"] for x in f["levels"]],"eigen exponents",f["eigen"],"slope",f["slope"])
    d,w=dyadic_trial(f)
    D,c=evaluate(*a,w,delta=d)
    print("fixed finite penalty:",float(c),"tight stalled edges:",f["tight_stall"][0])
