"""A259. A cut-encoded worst-target transport family, exact rational.

build(n,edges) accepts vertices 1..n and integer edge weights (default 1).
cut_certificate(instance,seed) gives a feasible transport contrast witness;
it improves the given cut by single flips, NOT a global cut optimizer.
decode(instance,g) rounds any cost-table dual potential by threshold.
euclidean(instance) produces equal-mean/equal-second-moment uniform clouds.
Stdlib only.
"""
from fractions import Fraction as F

def _edges(n,edges):
    if type(n) is not int or n<1:raise ValueError("n must be positive integer")
    E={}
    for row in edges:
        if len(row)==2:u,v=row;w=1
        elif len(row)==3:u,v,w=row
        else:raise ValueError("edge must contain two vertices and optional weight")
        if any(type(x) is not int for x in (u,v,w)) or not 1<=u<=n or not 1<=v<=n or u==v or w<=0:
            raise ValueError("invalid positive weighted edge")
        a,b=sorted((u,v))
        E[a,b]=E.get((a,b),0)+w
    return tuple((a,b,w) for (a,b),w in sorted(E.items()))

def build(n,edges):
    E=_edges(n,edges);d=[0]*(n+1)
    for u,v,w in E:d[u]+=w;d[v]+=w
    K=1+max(d[1:]);low=2*min(d[1:])+(2*n-1)*K
    D=[2*x+(2*n-1)*K-low for x in d]
    def c(zero=(),one=()):
        return tuple(0 if j in zero else 1 if j in one else 2 for j in range(n+1))
    A=[];B=[]
    for i in range(1,n+1):
        if d[i]:A.append((("degree",i),c((i,)),d[i]))
        A.append((("hinge0",i),c((0,i)),K))
        A.append((("hinge1",i),c((0,),(i,)),K))
        B.append((("single",i),c((i,)),K))
    for u,v,w in E:B.append((("edge",u,v),c((u,v)),2*w))
    A.append((("base",),c((0,),tuple(range(1,n+1))),low))
    for i in range(1,n+1):
        if D[i]:A.append((("extra",i),c((0,),(i,)),D[i]))
    B.append((("anchor",),c((0,)),n*K+low+sum(D[1:])))
    S=sum(w for tag,r,w in A)
    assert S==sum(w for tag,r,w in B)
    assert all(sum(w*r[j] for tag,r,w in A)-sum(w*r[j] for tag,r,w in B)==-2*n*K
               for j in range(n+1))
    return {"n":n,"edges":E,"degree":tuple(d),"K":K,"scale":S,
            "alpha_raw":tuple(A),"beta_raw":tuple(B),"euclidean_baseline":F(2*n*K,S)}

def _bits(I,seed):
    x=tuple(seed)
    if len(x)!=I["n"] or any(v not in (0,1) for v in x):raise ValueError("expect n cut bits")
    return (0,)+tuple(map(int,x))

def score_raw(I,g):
    g=tuple(map(F,g))
    if len(g)!=I["n"]+1:raise ValueError("one coordinate per target including anchor")
    def s(A):return sum((w*min(a-x for a,x in zip(r,g)) for tag,r,w in A),F(0))
    return s(I["alpha_raw"])-s(I["beta_raw"])

def size(I,seed):
    z=_bits(I,seed)
    return sum(w for i,j,w in I["edges"] if z[i]!=z[j])

def decode(I,g):
    g=tuple(map(F,g))
    if len(g)!=I["n"]+1:raise ValueError("one coordinate per target including anchor")
    top=max(g);u=tuple(max(v-top,-2) for v in g)
    P=tuple(min(F(1),max(F(0),v-u[0])) for v in u)
    tests=[tuple(int(P[i]>=a) for i in range(1,len(P)))
           for a in sorted({v for v in P[1:] if v>0})]
    zero=(0,)*I["n"]
    z=max([zero]+tests,key=lambda x:size(I,x))
    val=size(I,z)
    assert val>=score_raw(I,g)
    return {"cut":z,"cut_weight":val}

def cut_certificate(I,seed):
    n,K,S=I["n"],I["K"],I["scale"]
    z=list(_bits(I,seed));adj=[[] for _ in z]
    for u,v,w in I["edges"]:adj[u].append((v,w));adj[v].append((u,w))
    while True:
        u=next((i for i in range(1,n+1)
                if 2*sum(w for j,w in adj[i] if z[i]!=z[j])<I["degree"][i]),None)
        if u is None:break
        z[u]^=1
    k=[0]*(n+1);Ap=[];Bp=[]
    for tag,r,w in I["beta_raw"]:
        if tag[0]=="anchor":j=0
        elif tag[0]=="single":j=tag[1]
        else:
            u,v=tag[1:];j=u if z[u]>=z[v] else v;k[j]+=w//2
        Bp.append(((j,w),))
    for tag,r,w in I["alpha_raw"]:
        typ=tag[0];i=tag[1] if len(tag)>1 else 0
        d=I["degree"][i]
        if typ in ("base","extra"):row=((0,w),)
        elif typ=="degree":row=((i,w),)
        elif typ=="hinge0":
            a=K if z[i] else K+2*k[i]-d
            row=((i,a),(0,K-a))
        else:
            a=2*k[i]-d if z[i] else 0
            row=((i,a),(0,K-a))
        Ap.append(tuple((j,h) for j,h in row if h))
    def verify(rows,plan):
        margins=[0]*(n+1);cost=0
        for (tag,r,w),edges in zip(rows,plan):
            assert sum(h for j,h in edges)==w
            for j,h in edges:
                assert h>0 and r[j]-z[j]==min(a-x for a,x in zip(r,z))
                margins[j]+=h;cost+=r[j]*h
        return tuple(margins),cost
    a,A=verify(I["alpha_raw"],Ap);b,B=verify(I["beta_raw"],Bp)
    best=size(I,z[1:])
    assert a==b and A-B==best==score_raw(I,z)
    return {"cut":tuple(z[1:]),"weight":best,"target":tuple(F(w,S) for w in a),
            "alpha_plan":tuple(Ap),"beta_plan":tuple(Bp),"potentials":tuple(z),
            "costs":(F(A,S),F(B,S)),"achieved_difference":F(best,S)}

def euclidean(I,max_copies=400):
    S=I["scale"];m=I["n"]+1
    if 2*S>max_copies:raise ValueError("explicit distinct Euclidean copies exceed guard")
    sides=[]
    for A in (I["alpha_raw"],I["beta_raw"]):
        expanded=[]
        for tag,c,w in A:
            b=F(sum(c),m)
            x=tuple((b-a)/2 for a in c)
            expanded.extend((x,c) for _ in range(w))
        sides.append(expanded)
    D=sum((sum(z*z for z in x) for x,c in sides[1]),F(0))/S
    D-=sum((sum(z*z for z in x) for x,c in sides[0]),F(0))/S
    pads=((D+1)/2,(1-D)/2)
    cloud=[];index=0
    for L,u in zip(sides,pads):
        temp=[]
        for x,c in L:
            for sign in (-1,1):
                aux=[F(0)]*(2*S);aux[index]=F(sign)
                temp.append((x+tuple(aux)+(sign*u,),F(1,2*S)))
            index+=1
        cloud.append(tuple(temp))
    sites=tuple(tuple(F(i==j)-F(1,m) for i in range(m))+(F(0),)*(2*S+1) for j in range(m))
    return {"alpha":cloud[0],"beta":cloud[1],"sites":sites,"baseline":I["euclidean_baseline"]}
