"""Certified posterior-grid exterior pressure, with rational cone resolvents.

Dependencies: reversible_memory.py (A62), reflected_pressure.py (A64),
entropy_pressure.py (A63, transitive). Python standard library only.
Strictly positive effective transition, exact rational input. Exterior
degree=2 and weight=3 gives the predictive entropy-gap root exponent.
    python grid_pressure.py model.json 128 --steps 24 --max-states 200
No entropy value or empirical filtering guarantee is reported.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations_with_replacement
import json
from math import lcm
from reversible_memory import ReversibleMemory
from reflected_pressure import ReflectedPressure


def round_simplex(values,H):
    vals=tuple(map(Q,values))
    if H<1 or not vals or min(vals)<0 or sum(vals)!=1:
        raise ValueError("need positive mesh and a probability vector")
    vals=tuple(v*H for v in vals)
    base=[v.numerator//v.denominator for v in vals]
    perm=sorted(range(len(vals)),key=lambda i:(base[i]-vals[i],i))
    for i in perm[:H-sum(base)]:
        base[i]+=1
    return tuple(base)


def _solve(A,b):
    rows=[]
    for row,rhs in zip(A,b):
        q=tuple(row)+(rhs,)
        scale=lcm(*(x.denominator for x in q))
        rows.append([int(x*scale) for x in q])
    n=len(rows)
    prev=1
    for i in range(n):
        j=next((j for j in range(i,n) if rows[j][i]),None)
        if j is None:
            return None
        rows[i],rows[j]=rows[j],rows[i]
        p=rows[i][i]
        for j in range(i+1,n):
            t=rows[j][i]
            for k in range(i+1,n+1):
                rows[j][k],rem=divmod(p*rows[j][k]-t*rows[i][k],prev)
                if rem:
                    raise ArithmeticError("fraction-free elimination lost exactness")
            rows[j][i]=0
        prev=p
    out=[Q(0)]*n
    for i in range(n-1,-1,-1):
        out[i]=(Q(rows[i][-1])-sum(rows[i][j]*out[j] for j in range(i+1,n)))/rows[i][i]
    return out

def _pd(A):
    B=[list(a) for a in A]
    for i in range(len(B)):
        p=B[i][i]
        if p<=0:
            return False
        for j in range(i+1,len(B)):
            for k in range(i+1,len(B)):
                B[j][k]-=B[j][i]*B[i][k]/p
    return True


class ConeResolvent:
    """Caller supplies an exactly cone-preserving linear map in upper-triangle
    coordinates of successive real symmetric matrix blocks. The solver does
    not infer positivity from coefficient signs or finite tests.
    """
    def __init__(self,matrix,dims):
        self.dims=tuple(dims)
        self.coords=tuple(tuple(combinations_with_replacement(range(d),2)) for d in dims)
        self.B=tuple(tuple(map(Q,row)) for row in matrix)
        self.rhs=tuple(Q(i==j) for block in self.coords for i,j in block)
        if len(self.B)!=len(self.rhs) or any(len(row)!=len(self.B) for row in self.B):
            raise ValueError("matrix and symmetric block dimensions disagree")

    def _blocks_pd(self,v):
        off=0
        for d,coords in zip(self.dims,self.coords):
            K=[[Q(0)]*d for _ in range(d)]
            for i,j in coords:
                K[i][j]=K[j][i]=v[off]
                off+=1
            if not _pd(K):
                return False
        return True

    def above(self,s):
        s=Q(s)
        if s<=0:
            return False
        A=[[(s if i==j else 0)-x for j,x in enumerate(row)] for i,row in enumerate(self.B)]
        v=_solve(A,self.rhs)
        return v is not None and self._blocks_pd(v)

    def upper_by_power(self,s,steps):
        """One-sided test: T**m I < s**m I for some m <= steps.
        A false result is inconclusive, not a lower certificate."""
        s=Q(s)
        if s<=0:
            return False
        v=self.rhs
        for _ in range(steps):
            v=tuple(sum(x*y for x,y in zip(row,v) if x and y)/s for row in self.B)
            if self._blocks_pd(tuple(x-y for x,y in zip(self.rhs,v))):
                return True
        return False

    def bracket(self,steps):
        if steps<0:
            raise ValueError("steps must be nonnegative")
        norm=max((sum(map(abs,row)) for row in self.B),default=Q(0))
        if not norm:
            return Q(0),Q(0)
        l,h=Q(0),norm
        for _ in range(steps):
            x=(l+h)/2
            if self.above(x):
                h=x
            else:
                l=x
        return l,h


def _components(edges):
    forward=[{j for j,c,M in out.values()} for out in edges]
    reverse=[set() for _ in edges]
    for i,F in enumerate(forward):
        for j in F:
            reverse[j].add(i)
    def reach(start,E):
        done={start}
        todo=[start]
        while todo:
            tip=todo.pop()
            for j in E[tip]-done:
                done.add(j)
                todo.append(j)
        return done
    free=set(range(len(edges)))
    while free:
        u=min(free)
        S=reach(u,forward)&reach(u,reverse)
        free-=S
        yield sorted(S)


class GridPressure:
    def __init__(self,model,H,degree=2,weight=3,max_states=200,max_dimension=512):
        self.ext=ReflectedPressure(model,degree,weight)
        self.H,self.degree,self.weight=H,degree,weight
        pmin=min(p for row in model.P for p in row)
        if pmin<=0 or not isinstance(H,int) or H*pmin<2:
            raise ValueError("strictly positive P and grid*min(P)>=2 are required")
        if min(max_states,max_dimension)<1:
            raise ValueError("size caps must be positive")
        self.eps=1/(H*pmin)
        self.nodes=[]
        lookup={}
        def push(a,n):
            key=(a,n)
            if key not in lookup:
                if len(self.nodes)>=max_states:
                    raise ValueError("grid exceeds max_states; no certificate")
                lookup[key]=len(self.nodes)
                self.nodes.append(key)
            return lookup[key]
        for a in self.ext.live:
            ids=self.ext.ids[a]
            mass=sum(model.pi[i] for i in ids)
            push(a,round_simplex([model.pi[i]/mass for i in ids],H))
        self.edges=[]
        for i,(a,n) in enumerate(self.nodes):
            out={}
            for b in self.ext.live:
                M=self.ext.transfer[a,b]
                if not any(any(row) for row in M):
                    continue
                x=tuple(sum(Q(g,H)*model.P[j][k] for g,j in zip(n,self.ext.ids[a]))
                        for k in self.ext.ids[b])
                mass=sum(x)
                j=push(b,round_simplex([v/mass for v in x],H))
                out[b]=(j,mass,M)
            self.edges.append(out)
        dims=[len(self.ext.slots[a]) for a,_ in self.nodes]
        coords=[list(combinations_with_replacement(range(d),2)) for d in dims]
        offs=[0]
        for c in coords:
            offs.append(offs[-1]+len(c))
        if offs[-1]>max_dimension:
            raise ValueError("linear dimension exceeds max_dimension; no certificate")
        T=[[Q(0)]*offs[-1] for _ in range(offs[-1])]
        for i,out in enumerate(self.edges):
            for j,mass,M in out.values():
                scale=mass**(-weight)
                for col,(u,v) in enumerate(coords[i],offs[i]):
                    for row,(a,b) in enumerate(coords[j],offs[j]):
                        f=M[u][a]*M[v][b]
                        if u!=v:
                            f+=M[v][a]*M[u][b]
                        T[row][col]+=scale*f
        self.resolvent=ConeResolvent(T,dims)
        self.components=[]
        for block in _components(self.edges):
            idx=[i for j in block for i in range(offs[j],offs[j+1])]
            self.components.append(ConeResolvent([[T[i][j] for j in idx] for i in idx],
                                                  [dims[j] for j in block]))

    def interval(self,steps=24):
        boxes=[piece.bracket(steps) for piece in self.components]
        l=max((a for a,b in boxes),default=Q(0))
        h=max((b for a,b in boxes),default=Q(0))
        return dict(grid_nodes=len(self.nodes),linear_dimension=len(self.resolvent.B),
                    epsilon=self.eps,grid_lower=l,grid_upper=h,
                    rho_lower=l*(1-self.eps)**self.weight,
                    rho_upper=h*(1+self.eps)**self.weight)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("model_json")
    p.add_argument("grid",type=int)
    p.add_argument("--degree",type=int,default=2)
    p.add_argument("--weight",type=int,default=3)
    p.add_argument("--steps",type=int,default=24)
    p.add_argument("--max-states",type=int,default=200)
    p.add_argument("--max-dimension",type=int,default=512)
    a=p.parse_args()
    try:
        with open(a.model_json,encoding="utf-8") as f:
            m=ReversibleMemory(**json.load(f,parse_float=str))
        out=GridPressure(m,a.grid,a.degree,a.weight,a.max_states,a.max_dimension).interval(a.steps)
        print(json.dumps(out,default=str))
    except (ValueError,ZeroDivisionError,OSError) as exc:
        p.error(str(exc))


if __name__=="__main__":
    main()
