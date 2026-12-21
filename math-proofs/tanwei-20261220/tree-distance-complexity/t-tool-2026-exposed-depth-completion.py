"""A300: grouped rooted tree bounds, exact rational certificates.
heights[i]=(intercept, group index or None), h_i=a_i+x_group.
boxes[g]=(lo,hi); bounds[(i,j)]=(lower, upper_or_None), i<j.
solve_small_exposure projects to groups occurring at positive-lower endpoints.
Candidate limit deliberately raises RuntimeError, never returns false for it.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb


class Grouped:
    def __init__(self, heights, boxes, bounds):
        heights = tuple(heights)
        self.a = tuple(F(a) for a,g in heights)
        self.g = tuple(0 if g is None else g+1 for a,g in heights)
        self.b = ((F(0),F(0)),)+tuple((F(l),F(u)) for l,u in boxes)
        if not self.a or any(not 0<=g<len(self.b) for g in self.g):
            raise ValueError("label count or group index")
        if any(g is not None and g<0 for a,g in heights):
            raise ValueError("negative input group index")
        if any(l>u for l,u in self.b):
            raise ValueError("empty parameter box")
        self.u,self.l = [],[]
        for (i,j),(l,u) in bounds.items():
            if not (0<=i<j<len(self.a)):
                raise ValueError("invalid label pair")
            l,u = F(l), (None if u is None else F(u))
            if not 0<=l or u is not None and u<l:
                raise ValueError("invalid distance bounds")
            if u is not None:
                self.u.append((i,j,u))
            if l>0:
                self.l.append((i,j,l))
        self.exposed = tuple(sorted(({self.g[i] for i,j,l in self.l} |
                                     {self.g[j] for i,j,l in self.l}) - {0}))
        self.dist = self._closure()

    def _closure(self):
        n=len(self.b)
        d=[[None]*n for _ in range(n)]
        def add(i,j,c):
            if d[i][j] is None or c>d[i][j]:
                d[i][j]=c
        for i,(lo,hi) in enumerate(self.b):
            add(i,i,F(0)); add(0,i,lo); add(i,0,-hi)
        for a,g in zip(self.a,self.g):
            add(0,g,-a)
        for i,j,u in self.u:
            a=self.a[i]-self.a[j]
            g,h=self.g[i],self.g[j]
            add(g,h,a-u)
            add(h,g,-a-u)
        for k in range(n):
            for i in range(n):
                if d[i][k] is not None:
                    for j in range(n):
                        if d[k][j] is not None:
                            add(i,j,d[i][k]+d[k][j])
            if any(d[i][i]>0 for i in range(n)):
                return None
        return d

    def lift(self, projected):
        """Coordinatewise least completion of the box, depth and cap system."""
        if self.dist is None:
            return None
        z=(F(0),)+tuple(map(F,projected))
        anchors=(0,)+self.exposed
        if len(z)!=len(anchors):
            raise ValueError("wrong projected dimension")
        y=[max(v+self.dist[a][g] for a,v in zip(anchors,z))
           for g in range(len(self.b))]
        if any(y[a]!=v for a,v in zip(anchors,z)):
            return None
        return tuple(y[1:])

    def completion(self, x):
        """Canonical max distance table, with root last; None if infeasible."""
        x=(F(0),)+tuple(map(F,x))
        if len(x)!=len(self.b):
            raise ValueError("wrong total dimension")
        for v,(l,u) in zip(x,self.b):
            if not l<=v<=u:
                return None
        h=[a+x[g] for a,g in zip(self.a,self.g)]
        n=len(h)
        c=[[F(0) for _ in h] for _ in h]
        if min(h)<0:
            return None
        for i,j,u in self.u:
            if abs(h[i]-h[j])>u:
                return None
            c[i][j]=c[j][i]=max(F(0),(h[i]+h[j]-u)/2)
        for k in range(n):
            for i in range(n):
                for j in range(i):
                    v=min(c[i][k],c[k][j])
                    if v>c[i][j]:
                        c[i][j]=c[j][i]=v
        if any(h[i]+h[j]-2*c[i][j]<l for i,j,l in self.l):
            return None
        d=[tuple(h[i]+h[j]-2*c[i][j] if i!=j else F(0)
                 for j in range(n))+(h[i],) for i in range(n)]
        return tuple(d)+(tuple(h)+(F(0),),)

    def hyperplanes(self):
        """Exact affine zero sets in exposed coordinates, with box faces."""
        d=self.dist
        if d is None:
            return ()
        e=(0,)+self.exposed
        k=len(e)-1
        off={a:i-1 for i,a in enumerate(e) if a}
        out=set()
        def add(const, plus, minus=()):
            coeff=[0]*k
            for a in plus:
                if a:
                    coeff[off[a]]+=1
            for a in minus:
                if a:
                    coeff[off[a]]-=1
            if any(coeff):
                first=next(t for t in coeff if t)
                out.add(tuple(F(t,first) for t in coeff)+(const/first,))
        for a in e:
            for b in e:
                add(d[a][b],(a,),(b,))
        for i,j,l in self.l:
            ends=(self.g[i],self.g[j])
            q0=self.a[i]+self.a[j]-l  # twice the upper meet
            add(q0,ends)
            for p,r,u in self.u:
                for a in e:
                    for b in e:
                        base=self.a[p]+self.a[r]-u+d[a][self.g[p]]+d[b][self.g[r]]
                        add(base-q0,(a,b),ends)
        return tuple(sorted(out))

    def solve_small_exposure(self, max_subsets=200000):
        """Return full grouped parameters or None (closed rational box)."""
        if self.dist is None:
            return None
        k=len(self.exposed)
        if not k:
            y=self.lift(())
            return y if y is not None and self.completion(y) is not None else None
        hs=self.hyperplanes()
        if comb(len(hs),k)>max_subsets:
            raise RuntimeError("exact arrangement enumeration limit exceeded")
        seen=set()
        for rows in combinations(hs,k):
            z=_intersection(rows)
            if z is None or z in seen:
                continue
            if any(not self.b[g][0]<=v<=self.b[g][1]
                   for g,v in zip(self.exposed,z)):
                continue
            seen.add(z)
            y=self.lift(z)
            if y is not None and self.completion(y) is not None:
                return y
        return None


def _intersection(rows):
    n=len(rows)
    z=[list(r) for r in rows]
    for j in range(n):
        q=next((i for i in range(j,n) if z[i][j]),None)
        if q is None:
            return None
        z[q],z[j]=z[j],z[q]
        b=z[j][j]
        z[j]=[v/b for v in z[j]]
        for i in range(n):
            if i!=j:
                a=z[i][j]
                z[i]=[v-a*w for v,w in zip(z[i],z[j])]
    return tuple(-z[i][-1] for i in range(n))


def color_instance(n, edges, slack=0):
    """One-sided bounds for 3-colouring; +slack relaxes, -slack tightens."""
    slack=F(slack)
    if not -F(1,2)<=slack<=F(1,2):
        raise ValueError("slack outside certificate window")
    h,b=[],{}
    def add_path(groups,u):
        start=len(h)
        h.extend((20,g) for g in groups)
        end=len(h)-1
        for i in range(start,end):
            b[i,i+1]=(0,F(u)+slack)
        b[start,end]=(F(30)-slack,None)
    for v in range(n):
        i=3*v
        add_path([None,i,None,i+1,None,i+2,None],31)
    for v,w in sorted(set(tuple(sorted(e)) for e in edges)):
        if not 0<=v<w<n:
            raise ValueError("require simple graph")
        for c in range(3):
            add_path([3*v+c,None,3*w+c],27)
    return h,[(0,4)]*(3*n),b


def coloring_parameters(colors):
    """Input colors 0..2, put selected depth at 0 and other two at 4."""
    if any(c not in (0,1,2) for c in colors):
        raise ValueError("expected colors 0,1,2")
    return tuple(0 if j==c else 4 for c in colors for j in range(3))


def decode_coloring(x, edges, slack=0):
    """Read a coloring from any feasible assignment with -1/2<=slack<1/2."""
    s=F(slack)
    if len(x)%3 or not -F(1,2)<=s<F(1,2):
        raise ValueError("wrong assignment size or slack")
    out=[]
    for i in range(0,len(x),3):
        m=min(range(3),key=lambda j:x[i+j])
        if x[i+m]>1+2*s:
            return None
        out.append(m)
    return tuple(out) if all(out[i]!=out[j] for i,j in edges) else None
