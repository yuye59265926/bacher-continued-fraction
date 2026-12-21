"""A301: realize finite binary menus as rooted-tree calibration boxes.

Give disjoint nonempty classes of hashable names and allowed cross pairs.
Data model is Grouped-compatible (no dependency): h_i=B+x_group or B.
Perturbations map an observed index pair (i,j) to its signed bound change,
independently in [-1,1]; only that pair's observed side changes.
"""
from fractions import Fraction as F
from itertools import combinations


class BoxMenus:
    def __init__(self, classes, allowed):
        self.classes = tuple(tuple(c) for c in classes)
        if not self.classes or any(not c for c in self.classes):
            raise ValueError("nonempty ordered classes required")
        flat=tuple(v for c in self.classes for v in c)
        if len(set(flat))!=len(flat):
            raise ValueError("labels must be distinct")
        group={v:i for i,c in enumerate(self.classes) for v in c}
        self.allowed=set()
        for a,b in allowed:
            if a not in group or b not in group or group[a]==group[b]:
                raise ValueError("allowed pairs must be cross-class labels")
            self.allowed.add(frozenset((a,b)))
        M=len(flat)
        self.code={v:64*(2*M*M*p+p*p+1) for p,v in enumerate(flat)}
        self.R,self.W=4,16
        self.boxes=tuple((self.code[c[0]]-self.R,self.code[c[-1]]+self.R)
                         for c in self.classes)
        P=max(b for a,b in self.boxes)
        self.B,self.Q=10*P+100,2*P+10
        self.S=2*(self.B-self.Q)
        self.h,self.b,self.blocks=[],{},[]
        self.gaps=[[] for _ in self.classes]
        for g,c in enumerate(self.classes):
            layout=(g,g,None,None)
            U=self.S+4*P+16
            self._block(layout,[U,U,U])
            for a,b in zip(c,c[1:]):
                lo=self.code[a]+self.R
                hi=self.code[b]-self.R
                i=self._block(layout,[self.S+lo,self.S-4,self.S-hi])
                self.gaps[g].append((i,lo,hi))
        for i,j in combinations(range(len(self.classes)),2):
            for a in self.classes[i]:
                for b in self.classes[j]:
                    if frozenset((a,b)) not in self.allowed:
                        d=self.code[a]-self.code[b]
                        self._block((i,i,j,j),[self.S+d-self.W,self.S-4,
                                                 self.S-d-self.W])

    def _block(self,g,U):
        i=len(self.h)
        self.h.extend((self.B,a) for a in g)
        for j,u in zip(range(i,i+3),U):
            self.b[j,j+1]=(0,u)
        self.b[i,i+3]=(self.S,None)
        self.blocks.append(i)
        return i

    def _delta(self,deltas):
        out={}
        for p,d in ({} if deltas is None else deltas).items():
            v=F(d)
            if p not in self.b or abs(v)>1:
                raise ValueError("bad observation key or perturbation")
            out[p]=v
        return out

    def data(self,deltas=None):
        """Full ordinary Grouped-compatible input."""
        ds=self._delta(deltas)
        b={}
        for p,(l,u) in self.b.items():
            d=ds.get(p,0)
            b[p]=(l+d,None) if u is None else (l,u+d)
        return tuple(self.h),self.boxes,b

    def bands(self,deltas=None):
        """The complete coordinate bands after one-group constraints."""
        ds=self._delta(deltas)
        result=[]
        for (lo,hi),c,gaps in zip(self.boxes,self.classes,self.gaps):
            out={}
            for a,(i,raw_l,raw_r) in zip(c,gaps):
                shift_l=ds.get((i,i+1),0)-ds.get((i,i+3),0)
                shift_r=ds.get((i,i+3),0)-ds.get((i+2,i+3),0)
                out[a]=(F(lo),F(raw_l)+shift_l)
                lo=F(raw_r)+shift_r
            out[c[-1]]=(F(lo),F(hi))
            result.append(out)
        return tuple(result)

    def projected_components(self,deltas=None,limit=100000):
        """Enumerate (menu choice, closed product component); raises if capped."""
        bands=self.bands(deltas)
        count=0
        def dfs(chosen):
            nonlocal count
            g=len(chosen)
            if g==len(self.classes):
                count+=1
                if count>limit:
                    raise RuntimeError("component enumeration limit exceeded")
                yield chosen,tuple(bands[i][v] for i,v in enumerate(chosen))
            else:
                for v in self.classes[g]:
                    if all(frozenset((u,v)) in self.allowed for u in chosen):
                        yield from dfs(chosen+(v,))
        yield from dfs(())

    def _depths(self,x):
        x=tuple(map(F,x))
        if len(x)!=len(self.boxes):
            raise ValueError("wrong parameter dimension")
        if any(not l<=a<=u for a,(l,u) in zip(x,self.boxes)):
            return None
        return tuple(F(a)+(0 if g is None else x[g]) for a,g in self.h)

    def physical_test(self,x,deltas=None):
        """Test all observed path blocks directly, no menu/clique oracle."""
        ds=self._delta(deltas)
        h=self._depths(x)
        if h is None:
            return False
        for i in self.blocks:
            L=self.S+ds.get((i,i+3),0)
            d=self._pair(h,ds,i,i+3)
            if d<L:
                return False
        return True

    def _pair(self, h, ds, i, j):
        if i==j:
            return F(0)
        if i//4!=j//4:
            return h[i]+h[j]
        i,j=sorted((i,j))
        w=min((h[k]+h[k+1]-self.b[k,k+1][1]-ds.get((k,k+1),0))/2
              for k in range(i,j))
        return h[i]+h[j]-2*max(F(0),w)

    def distance(self,x,i,j,deltas=None):
        """Largest simultaneous distance even before checking lower bounds;
        distinguished root is len(self.h). Query within the parameter box.
        """
        ds=self._delta(deltas)
        h=self._depths(x)
        r=len(self.h)
        if h is None or not (0<=i<=r and 0<=j<=r):
            raise ValueError("bad query")
        if i==r or j==r:
            return F(0) if i==j else h[min(i,j)]
        return self._pair(h,ds,i,j)


def clique_instance(n,k,edges):
    """Parsimonious copy construction: indices of the chosen originals rise."""
    if not 1<=k<=n:
        raise ValueError("require 1 <= k <= n")
    E=sorted({tuple(sorted(e)) for e in edges})
    if any(not 0<=a<b<n for a,b in E):
        raise ValueError("require a simple graph on 0..n-1")
    return BoxMenus([[(i,v) for v in range(n)] for i in range(k)],
                    [((i,a),(j,b)) for i,j in combinations(range(k),2) for a,b in E])
