"""A347: rational zero-mask rigidity certificates, standard library.

certify(mask,r): mask[i] lists actual zero columns, m>r>=3, >=r*m zeros.
If feasible, rho=||M-J/m|| is at least rho_lower. 'empty' is infeasible;
other responses need not decide feasibility. Per-component D,E are exact.
cubic(m): a constructive 7+8 witness; M entries are enclosures, not midpoints.
planes(mask,r): entries of the unique optimizer for an all-plane mask.
Example: z=[tuple((i+k)%7 for k in (0,1,3)) for i in range(7)];
assert certify(z,3)["all_planes"]. No external data or libraries.
"""
from fractions import Fraction as F
from math import isqrt


def I(x): return F(x), F(x)
def add(a,b): return a[0]+b[0],a[1]+b[1]
def sub(a,b): return a[0]-b[1],a[1]-b[0]
def mul(a,b):
    z=[x*y for x in a for y in b]
    return min(z),max(z)
def div(a,b):
    if b[0]<=0<=b[1]:
        raise ValueError("denominator uncertain; use more bits")
    return mul(a,(1/b[1],1/b[0]))
def sqrt(x,bits):
    if x<0 or not isinstance(bits,int) or bits<8:
        raise ValueError("requires nonnegative sqrt input and integer bits>=8")
    x=F(x)
    u=1<<bits
    n=isqrt((x.numerator*u*u)//x.denominator)
    return F(n,u),F(n,u) if F(n*n,u*u)==x else F(n+1,u)


def constants(r,bits):
    y=sqrt(r-1,bits)
    g=add(I(r),y)
    tau=div(I(1),add(y,div(I(1),add(y,I(1)))))
    b=div(I(1),mul(mul(I(2),y),mul(g,g)))
    return tau,b,div(b,mul(I(r),g))


def rho(tau,m):
    return div(I(1),sub(mul(I(m),tau),I(1)))


def certify(mask,r,bits=64):
    rows=[tuple(z) for z in mask]
    m=len(rows)
    if type(r) is not int or not m>r>=3:
        raise ValueError("requires integers m>r>=3")
    cols=[[] for _ in rows]
    for i,z in enumerate(rows):
        if len(z)!=len(set(z)) or any(type(j) is not int or not 0<=j<m for j in z):
            raise ValueError("invalid zero column list")
        for j in z: cols[j].append(i)
    if sum(map(len,rows))<m*r:
        raise ValueError("fewer than r*m zero cells")
    k=max(map(len,rows+cols))
    if k==m: return {"kind":"empty"}
    tau,b,g=constants(r,bits)
    base=rho(tau,m)
    if k>r:
        return {"kind":"overdegree","base":base,"max_degree":k,
                "rho_lower":max(base[0],sqrt(F(k,(m-1)*(m-k)),bits)[0])}
    A=[{} for _ in rows]
    for col in cols:
        for i in col:
            for j in col:
                if i!=j: A[i][j]=A[i].get(j,0)+1
    d=r*(r-1)
    seen=set(); blocks=[]
    for a in range(m):
        if a in seen: continue
        seen.add(a); stack=[a]; part=[]
        while stack:
            i=stack.pop(); part.append(i)
            for j in A[i]:
                if j not in seen:
                    seen.add(j); stack.append(j)
        D=E=0; n=len(part)
        for i in part:
            u=dict(A[i]); u[i]=1
            D+=sum(w*(w-1) for w in A[i].values())
            Ei=d*sum(w*w for w in u.values())
            Ei-=sum(w*aij*u.get(k,0) for j,w in u.items() for k,aij in A[j].items())
            assert Ei>=0 and Ei%2==0 and (n==d+1 or Ei>=2)
            E+=Ei
        assert D%4==0
        plane=n==d+1 and D==0
        assert plane==(D==0 and E==0)
        defect=div(add(mul(b,I(D)),mul(g,I(E))),I(r*n))
        blocks.append({"rows":tuple(sorted(part)),
                       "cols":tuple(sorted({j for i in part for j in rows[i]})),
                       "n":n,"D":D,"E":E,"plane":plane,
                       "tau_upper":tau[1]-defect[0]})
    return {"kind":"regular","base":base,"blocks":blocks,
            "rho_lower":max(rho(I(c["tau_upper"]),m)[0] for c in blocks),
            "all_planes":all(c["plane"] for c in blocks)}


def assemble(mask,blocks,tau):
    m=len(mask); opt=rho(tau,m); T=mul(I(m),opt)
    outside=div(add(I(1),div(T,I(m))),I(m))
    M=[[outside for _ in mask] for _ in mask]
    for R,S,Q,taui in blocks:
        q=I(F(1,len(R)))
        mu=mul(T,sub(I(F(1,m)),q))
        t=div(mul(T,sub(tau,q)),sub(taui,q))
        for ai,i in enumerate(R):
            for bj,j in enumerate(S):
                M[i][j]=div(sub(add(I(1),mu),mul(t,sub(Q[ai][bj],q))),I(m))
    for i,z in enumerate(mask):
        for j in z:
            assert M[i][j][0]<=0<=M[i][j][1]
            M[i][j]=I(0)
    return {"M":M,"rho":opt,"mask":mask,"sizes":[len(B[0]) for B in blocks]}


def polar_plane(mask,R,S,r,bits):
    n=len(R); y=sqrt(r-1,bits)
    return [[add(I(F(1,n)),div(I(int(j in mask[i])-F(r,n)),y))
             for j in S] for i in R]


def planes(mask,r,bits=64):
    mask=[tuple(z) for z in mask]
    res=certify(mask,r,bits)
    if not res.get("all_planes",False): raise ValueError("not an all-plane mask")
    t=constants(r,bits)[0]; blocks=[]
    for c in res["blocks"]:
        R,S=c["rows"],c["cols"]
        blocks.append((R,S,polar_plane(mask,R,S,r,bits),t))
    return assemble(mask,blocks,t)


def cubic(m,bits=64):
    if type(m) is not int or m<7: raise ValueError("requires integer m>=7")
    b=m%7
    if m<8*b: raise ValueError("not representable by 7 and 8")
    sizes=[7]*((m-8*b)//7)+[8]*b
    t7=constants(3,bits)[0]
    R3=div(I(1),sqrt(3,bits))
    t8=add(I(F(1,4)),div(R3,I(2)))
    blocks=[]; mask=[]; k=0
    for n in sizes:
        R=tuple(range(k,k+n))
        supp=[{(i+j)%n for j in (0,1,3)} for i in range(n)]
        mask.extend(tuple(k+j for j in sorted(z)) for z in supp)
        if n==7:
            Q=polar_plane(mask,R,R,3,bits)
        else:
            def entry(u,v):
                return sub(div(add(I(u+v),mul(I(u-v),R3)),I(2)),I(F(1,4)))
            Q=[[entry(int(j in z),int((j+4)%8 in z)) for j in range(8)] for z in supp]
        blocks.append((R,R,Q,t7 if n==7 else t8))
        k+=n
    return assemble(mask,blocks,t8 if b else t7)
