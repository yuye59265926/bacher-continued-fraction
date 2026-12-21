"""A440: W2 repair to a prescribed squared-Frechet mean on a finite tree.

Inputs and outputs are exact rational except for roots represented by certified
brackets. The requested location and source atoms must be vertices (subdivide
edges first). A move is (source, (u,v,t), mass), u<=v, t from u; (u,u,0)
denotes a vertex. Query cost is W2^2, not the mean loss.
"""
from fractions import Fraction as F
from collections import defaultdict


class TargetTreeMean:
    def __init__(self,edges,masses,target):
        self.w=tuple(map(F,masses));n=len(self.w);self.n=n
        if n<1 or any(w<0 for w in self.w) or sum(self.w)!=1:
            raise ValueError("source masses must be a probability")
        if type(target) is not int or not 0<=target<n:raise ValueError("invalid target")
        self.target=target
        E={}
        for i,j,l0 in edges:
            l=F(l0)
            if (type(i) is not int or type(j) is not int or
                not 0<=i<n or not 0<=j<n or i==j or l<=0):
                raise ValueError("invalid tree edge")
            k=(min(i,j),max(i,j))
            if k in E:raise ValueError("repeated edge")
            E[k]=l
        if len(E)!=n-1:raise ValueError("a tree with n-1 edges is required")
        self.E=E
        self.G=[[] for _ in range(n)]
        for (u,v),l in E.items():
            self.G[u].append((v,l));self.G[v].append((u,l))
        R,B=self._dist(target,True)
        self.R,self.branch=R,B
        moment=defaultdict(F)
        for v,w in enumerate(self.w):
            if v!=target:moment[B[v]]+=w*R[v]
        total=sum(moment.values())
        H=[b for b,m in moment.items() if 2*m>total]
        self.heavy=H[0] if H else None
        self.theta=2*moment[H[0]]-total if H else F(0)
        self.f=tuple(r if B[v]==self.heavy else -r for v,r in enumerate(R))
        self.D=sum(E.values(),F(0))
        self.dist={i:self._dist(i)[0] for i,w in enumerate(self.w) if w}
        self.active=tuple(self.dist)
        self.out=max((-z for z in self.f),default=F(0))

    def _dist(self,start,branched=False):
        D=[None]*self.n;B=[None]*self.n
        Q=[(start,-1,F(0),None)]
        for i,pr,d,b in Q:
            if D[i] is not None:raise ValueError("cycle in supplied tree")
            D[i],B[i]=d,b
            for j,l in self.G[i]:
                if j!=pr:Q.append((j,i,d+l,j if i==start else b))
        if len(Q)!=self.n:raise ValueError("disconnected tree")
        return tuple(D),tuple(B)

    @staticmethod
    def _v(i):return (i,i,F(0))

    def _position(self,u,v,t,l):
        if t==0:return self._v(u)
        if t==l:return self._v(v)
        return (u,v,t) if u<v else (v,u,l-t)

    def _row(self,i,lam):
        D=self.dist[i]
        val=None;vmin=None;vmax=None
        for (u,v),l in self.E.items():
            a,b=(u,v) if D[u]<D[v] else (v,u)
            z=D[a]
            slope=1 if self.f[b]>self.f[a] else -1
            t=F(0) if slope==1 else min(l,max(F(0),lam/2-z))
            cost=(z+t)**2
            mom=self.f[a]+slope*t
            value=cost+lam*mom
            move=(self._position(a,b,t,l),mom,cost)
            if val is None or value<val:
                val,vmin,vmax=value,move,move
            elif value==val:
                if mom<vmin[1]:vmin=move
                if mom>vmax[1]:vmax=move
        return val,vmin,vmax

    def dual(self,lam):
        """Exact dual value and extremal moments among row minimizers."""
        lam=F(lam)
        if lam<0:raise ValueError("nonnegative multiplier required")
        if self.heavy is None:
            raise ValueError("the original target is already the mean; use solve()")
        g,lo,hi=F(0),F(0),F(0);L=[];U=[]
        for i in self.active:
            val,a,b=self._row(i,lam)
            w=self.w[i]
            L.append((i,a[0],w));U.append((i,b[0],w))
            g+=w*val;lo+=w*a[1];hi+=w*b[1]
        return {"lambda":lam,"dual":g,"low_moment":lo,"high_moment":hi,
                "low_plan":tuple(L),"high_plan":tuple(U)}

    def _audit_point(self,i,pt):
        u,v,t=pt;t=F(t)
        if not all(type(j) is int and 0<=j<self.n for j in (u,v)) or u>v:
            raise ValueError("invalid position")
        ds=self.dist[i]
        if u==v and t==0:return ds[u],self.R[u],self.branch[u]
        l=self.E.get((u,v))
        if l is None or not 0<t<l:raise ValueError("invalid edge offset")
        h=min(self.R[u]+t,self.R[v]+l-t)
        b=self.branch[u] if self.R[u]>=self.R[v] else self.branch[v]
        return min(ds[u]+t,ds[v]+l-t),h,b

    def audit(self,plan):
        """Check source rows and target mean criterion; independently integrate cost."""
        source=[F(0)]*self.n;M=defaultdict(F);value=F(0)
        for i,pt,w0 in plan:
            w=F(w0)
            if type(i) is not int or i not in self.dist or w<=0:
                raise ValueError("invalid source weight")
            d,h,b=self._audit_point(i,pt)
            source[i]+=w; M[b]+=w*h;value+=w*d*d
        total=sum(M.values(),F(0))
        return {"primal":value,"source_ok":tuple(source)==self.w,
                "mean_ok":all(2*z<=total for z in M.values()),
                "signed_moment":2*M[self.heavy]-total if self.heavy is not None else F(0),
                "moments":dict(M)}

    def _with_optimal_lambda(self,A):
        need=-A["low_moment"];P=[]
        for (i,u,w),(_,v,_) in zip(A["low_plan"],A["high_plan"]):
            _,a,ba=self._audit_point(i,u);_,b,bb=self._audit_point(i,v)
            f1=a if ba==self.heavy else -a
            f2=b if bb==self.heavy else -b
            z=min(w,need/(f2-f1)) if f2>f1 else F(0)
            need-=z*(f2-f1)
            if w-z:P.append((i,u,w-z))
            if z:P.append((i,v,z))
        if need!=0:raise ArithmeticError("optimal moments failed to straddle zero")
        C=self.audit(P)
        if not C["source_ok"] or not C["mean_ok"] or C["primal"]!=A["dual"]:
            raise ArithmeticError("primal/dual certificate mismatch")
        return {"bounds":(A["dual"],A["dual"]),"plan":tuple(P),"dual":A,
                "mode":"exact","w1":self.theta}

    def at_lambda(self,lam):
        A=self.dual(lam)
        if A["low_moment"]<=0<=A["high_moment"]:
            return self._with_optimal_lambda(A)
        return {"mode":"one-sided","dual":A,"w1":self.theta}

    def solve(self,bits=40):
        """Rational primal/dual enclosure; exact when a sign bracket is hit."""
        if type(bits) is not int or bits<0:raise ValueError("nonnegative bits required")
        if self.heavy is None:
            return {"bounds":(F(0),F(0)),"mode":"already mean","w1":F(0),
                    "plan":tuple((i,self._v(i),self.w[i]) for i in self.active)}
        if not self.out:
            value=sum((self.w[i]*self.R[i]**2 for i in self.active),F(0))
            return {"bounds":(value,value),"mode":"target leaf","w1":self.theta,
                    "plan":tuple((i,self._v(self.target),self.w[i]) for i in self.active)}
        A=self.dual(0);B=self.dual(2*self.D**2/self.out)
        if not A["low_moment"]>0 or not B["high_moment"]<0:
            raise ArithmeticError("bad starting bracket")
        for _ in range(bits):
            q=(A["lambda"]+B["lambda"])/2
            X=self.at_lambda(q)
            if X["mode"]=="exact":return X
            X=X["dual"]
            if X["low_moment"]>0:A=X
            else:B=X
        a,b=A["low_moment"],B["high_moment"]
        w=-b/(a-b)
        P=tuple((i,q,w*z) for i,q,z in A["low_plan"] if w*z)+tuple(
                (i,q,(1-w)*z) for i,q,z in B["high_plan"] if (1-w)*z)
        C=self.audit(P);lo=max(A["dual"],B["dual"]);hi=C["primal"]
        if (not C["source_ok"] or not C["mean_ok"] or
            not 0<=hi-lo<=self.D*(B["lambda"]-A["lambda"])):
            raise ArithmeticError("bracketing witness failed")
        return {"bounds":(lo,hi),"plan":P,"mode":"bracket",
                "multipliers":(A["lambda"],B["lambda"]), "w1":self.theta}

    def unit_capacity(self):
        """Per-atom maximum exactly unit-signed-decrease move in the compact tree.

        W_p = theta for p>1 and a heavy branch iff every capacity >= theta.
        """
        if self.heavy is None:return {i:F(0) for i in self.active}
        return {i:max(d for j,d in enumerate(self.dist[i]) if
                      self.f[i]-self.f[j]==d) for i in self.active}
