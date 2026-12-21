"""Exact weighted-Gram sign inference on cycle blocks (A443).

Inputs: n, edges {(i,j): positive magnitude}, diagonal optional. Other
biconnected blocks are refused unless allow_fixed_other=True, in which
case their signs are fixed externally (default all -1). Ambient rank
unconstrained. Certificates use Fraction; no dependencies.
"""
from fractions import Fraction as F

def edge(x,y):
    return (x,y) if x<y else (y,x)

def psd_or_witness(M):
    """Return (PSD, None) or (False, rational z with z^T M z < 0)."""
    n=len(M)
    A=[list(map(F,row)) for row in M]
    if any(len(row)!=n for row in A) or any(A[i][j]!=A[j][i] for i in range(n) for j in range(i)):
        raise ValueError("symmetric square matrix required")
    B=[[F(i==j) for i in range(n)] for j in range(n)]
    for k in range(n):
        a=A[k][k]
        if a<0: return False,tuple(B[k])
        row=A[k]
        if a==0:
            for j in range(k+1,n):
                if row[j]:
                    t=-(A[j][j]+1)/(2*row[j])
                    return False,tuple(x+t*y for x,y in zip(B[j],B[k]))
            continue
        for i in range(k+1,n):
            s=row[i]/a
            if not s: continue
            B[i]=[x-s*y for x,y in zip(B[i],B[k])]
            for j in range(i,n):
                A[i][j]-=s*row[j]
                A[j][i]=A[i][j]
    return True,None

def edge_blocks(n,edges):
    """Tarjan edge blocks; isolated vertices create no edge block."""
    g=[[] for _ in range(n)]
    for i,j in edges:
        g[i].append(j); g[j].append(i)
    stack=[]; ans=[]; time=0
    seen=[None]*n; low=[None]*n
    def dfs(x,p):
        nonlocal time
        seen[x]=low[x]=time; time+=1
        for y in g[x]:
            if y==p: continue
            e=edge(x,y)
            if seen[y] is None:
                stack.append(e); dfs(y,x)
                low[x]=min(low[x],low[y])
                if low[y]>=seen[x]:
                    block=[]
                    while True:
                        f=stack.pop();block.append(f)
                        if f==e: break
                    ans.append(tuple(sorted(block)))
            elif seen[y]<seen[x]:
                stack.append(e);low[x]=min(low[x],seen[y])
    for x in range(n):
        if seen[x] is None: dfs(x,-1)
    return tuple(sorted(ans))

def is_cycle(B):
    deg={}
    for i,j in B:
        deg[i]=deg.get(i,0)+1;deg[j]=deg.get(j,0)+1
    return len(B)>=3 and all(d==2 for d in deg.values())

def induced_cycle_forces(n,weights,order,diagonal=None):
    """Exact local all-negative obstruction; non-invocation is inconclusive.
    n and weights use the graph's normal indexing; order must be chordless.
    When refused by PSD, return forced cycle product and witness on order.
    """
    order=tuple(order); k=len(order)
    if k<3 or len(set(order))!=k or any(not 0<=i<n for i in order):
        raise ValueError("invalid cycle")
    W={edge(*e):F(w) for e,w in weights.items() if w}
    if any(w<=0 for w in W.values()): raise ValueError("nonpositive magnitude")
    loop={edge(order[i],order[(i+1)%k]) for i in range(k)}
    D=(F(1),)*n if diagonal is None else tuple(map(F,diagonal))
    if len(D)!=n: raise ValueError("wrong diagonal")
    actual={edge(i,j) for i in order for j in order if i<j and edge(i,j) in W}
    if actual!=loop: raise ValueError("cycle missing an edge or has a chord")
    M=[[D[i] if i==j else -W.get(edge(i,j),F(0)) for j in order] for i in order]
    ok,z=psd_or_witness(M)
    return None if ok else ((-1)**(k+1),z)


def determinant(M):
    A=[list(map(F,row)) for row in M]
    z=F(1)
    for k in range(len(A)):
        i=next((i for i in range(k,len(A)) if A[i][k]),None)
        if i is None: return F(0)
        if i!=k: A[i],A[k]=A[k],A[i]; z=-z
        p=A[k][k]; z*=p
        for i in range(k+1,len(A)):
            a=A[i][k]/p
            for j in range(k+1,len(A)): A[i][j]-=a*A[k][j]
    return z

def shift_poly(M):
    """Low-first coefficients of det(M+tI), exact finite-difference interpolation."""
    n=len(M)
    y=[determinant([[a+(t if i==j else 0) for j,a in enumerate(row)]
                    for i,row in enumerate(M)]) for t in range(1,n+2)]
    result=[F(0)]*(n+1); basis=[F(1)]
    for k in range(n+1):
        for i,b in enumerate(basis):result[i]+=b*y[0]
        if k==n: break
        y=[v-u for u,v in zip(y,y[1:])]
        new=[F(0)]*(len(basis)+1)
        for i,b in enumerate(basis):
            new[i]-=b     # factor (t-(k+1))/(k+1)
            new[i+1]+=b/F(k+1)
        basis=new
    return tuple(result)

class BlockSignModel:
    def __init__(self,n,weights,diagonal=None,other_signs=None,allow_fixed_other=False):
        if n<1: raise ValueError("n must be positive")
        W={}
        for (x,y),w in weights.items():
            if not (0<=x<n and 0<=y<n and x!=y): raise ValueError("invalid support edge")
            e=edge(x,y);w=F(w)
            if w<=0 or e in W: raise ValueError("nonpositive or repeated edge")
            W[e]=w
        D=(F(1),)*n if diagonal is None else tuple(map(F,diagonal))
        if len(D)!=n: raise ValueError("wrong diagonal")
        bs=edge_blocks(n,W)
        cycles=[B for B in bs if is_cycle(B)]
        other=[B for B in bs if len(B)>1 and not is_cycle(B)]
        if other and not allow_fixed_other: raise ValueError("noncactus block needs fixed-mode opt in")
        available={e for B in other for e in B}
        other_signs={edge(*e):s for e,s in (other_signs or {}).items()}
        if not set(other_signs)<=available or any(s not in (-1,1) for s in other_signs.values()):
            raise ValueError("fixed signs must refer to noncycle nonbridge blocks")
        self.n,self.W,self.D,self.cycles,self.other_signs=n,W,D,tuple(cycles),other_signs
        self.designated=tuple(B[0] for B in self.cycles)

    def gram(self,adverse=(),shift=0):
        """Bad (adverse) product is (-1)^length; all others use the good product.
        Fixed signs off cycle blocks are not inferred."""
        bad=set(adverse)
        if any(i not in range(len(self.cycles)) for i in bad): raise ValueError("unknown cycle index")
        M=[[F(0)]*self.n for _ in range(self.n)]
        for i,d in enumerate(self.D): M[i][i]=d-F(shift)
        S=dict(self.other_signs)
        for i,e in enumerate(self.designated):
            if i not in bad: S[e]=1
        for (i,j),a in self.W.items(): M[i][j]=M[j][i]=S.get((i,j),-1)*a
        return M

    def report(self,shift=0):
        """Existence, marginally possible bad signs, and universal feasibility.
        A list of individually possible adverse cycles is not a joint menu.
        The PSD/witness records can be audited against gram().
        """
        k=len(self.cycles)
        top=psd_or_witness(self.gram(shift=shift))
        if not top[0]:
            return dict(any=False,all=False,top=top,one=(),bottom=None,forced_good=())
        one=tuple(psd_or_witness(self.gram((i,),shift)) for i in range(k))
        bot=psd_or_witness(self.gram(range(k),shift))
        return dict(any=True,all=bot[0],top=top,one=one,bottom=bot,
                    forced_good=tuple(i for i,c in enumerate(one) if not c[0]))

    def one_phase_interval(self,index,adverse_elsewhere=(),shift=0):
        """Let x=(-1)^(k-1) cos(phase around selected cycle).
        Returns exact feasible [lo,1], or None if even lo=1 is infeasible.
        Other signs stay real and are fixed by arguments. Selected edge phases
        must have the same magnitudes; no restriction on the number of
        negative signs in a gauge equivalent realization.
        """
        if index not in range(len(self.cycles)): raise ValueError("invalid cycle index")
        bad=set(adverse_elsewhere)
        if index in bad: raise ValueError("selected cycle must not be fixed")
        G=self.gram(bad,shift)
        if not psd_or_witness(G)[0]: return None
        C=self.cycles[index]
        V={v for e in C for v in e}; O=[v for v in range(self.n) if v not in V]
        outside=[[G[i][j] for j in O] for i in O]
        prod=F(1)
        for e in C: prod*=self.W[e]
        if psd_or_witness(self.gram(bad|{index},shift))[0]:
            return (F(-1),F(1))
        d0=shift_poly(outside)
        j=next(j for j,b in enumerate(d0) if b)
        d1=shift_poly(G)
        assert all(b==0 for b in d1[:j])
        lo=1-d1[j]/(2*prod*d0[j])
        assert -1<lo<=1
        return (lo,F(1))
