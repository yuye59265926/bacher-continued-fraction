"""A441: exact rational TV certificates for finite ordered exponential tilts.

Q_p(j) proportional to w_j p^(t_j-t_0) (1-p)^(t_max-t_j).
The tool deals with integer sufficient statistics, rational data, TV loss.
"""
from fractions import Fraction as F
from math import comb


def tv(P,Q):
    P,Q=tuple(map(F,P)),tuple(map(F,Q))
    if len(P)!=len(Q):
        raise ValueError("different table lengths")
    return sum((abs(a-b) for a,b in zip(P,Q)),F(0))/2


def hypergeom(N,K,n):
    if any(type(a) is not int for a in (N,K,n)) or not 0<=K<=N or not 0<=n<=N:
        raise ValueError("invalid hypergeometric parameters")
    return tuple(F(comb(K,k)*comb(N-K,n-k),comb(N,n)) for k in range(n+1))


class OrderedTilt:
    def __init__(self,t,w):
        t=tuple(t);w=tuple(map(F,w)); n=len(t)
        if (n<2 or len(w)!=n or any(v<=0 for v in w) or
            any(type(x) is not int for x in t) or any(a>=b for a,b in zip(t,t[1:]))):
            raise ValueError("increasing integer statistics and positive weights required")
        self.t=tuple(x-t[0] for x in t); self.w=w; self.M=self.t[-1]
        self.binomial=(self.t==tuple(range(self.M+1)) and
                       all(v==w[0]*comb(self.M,k) for k,v in enumerate(w)))

    @classmethod
    def binom(cls,n):
        if type(n) is not int or n<1:raise ValueError("positive binomial n")
        return cls(range(n+1),[comb(n,j) for j in range(n+1)])

    def _P(self,P):
        P=tuple(map(F,P))
        if len(P)!=len(self.t) or any(v<0 for v in P) or sum(P)!=1:
            raise ValueError("input must be a probability on the support")
        return P

    def rel_log_concave(self,P):
        P=self._P(P)
        I=[j for j,v in enumerate(P) if v]
        if I[-1]-I[0]+1!=len(I):return False
        R=tuple(p/w for p,w in zip(P,self.w)); t=self.t
        for j in I[1:-1]:
            a,b=t[j]-t[j-1],t[j+1]-t[j]
            if R[j]**(a+b)<R[j-1]**b*R[j+1]**a:return False
        return True

    def q(self,p):
        p=F(p)
        if not 0<=p<=1:raise ValueError("p outside [0,1]")
        A=tuple(w*p**t*(1-p)**(self.M-t) for w,t in zip(self.w,self.t))
        z=sum(A)
        return tuple(a/z for a in A)

    def _slope(self,Q,f):
        mu=sum(a*t for a,t in zip(Q,self.t))
        return sum((a*b*(t-mu) for a,b,t in zip(Q,f,self.t)),F(0))

    def _block(self,P,p):
        Q=self.q(p);mu=sum(q*t for q,t in zip(Q,self.t))
        c=tuple(q*(t-mu) for q,t in zip(Q,self.t))
        f=[F(a>b) for a,b in zip(P,Q)]
        if P==Q:return {"kind":"optimal","f":tuple(f),"p":p,"q":Q}
        tied=[i for i,(a,b) in enumerate(zip(P,Q)) if a==b]
        base=sum(a*b for a,b in zip(f,c))
        wlo=base+sum(min(F(0),c[i]) for i in tied)
        whi=base+sum(max(F(0),c[i]) for i in tied)
        if wlo>0:return {"kind":"right","derivatives":(wlo,whi)}
        if whi<0:return {"kind":"left","derivatives":(wlo,whi)}
        need=-wlo
        for i in tied:
            f[i]=F(c[i]<0)
            if c[i]!=0:
                z=min(need,abs(c[i]))/abs(c[i]);need-=z*abs(c[i])
                f[i]+=z if c[i]>0 else -z
        assert need==0 and self._slope(Q,f)==0
        return {"kind":"optimal","f":tuple(f),"p":p,"q":Q}

    def _interval_error(self,l,h,p):
        d=max(p-l,h-p)
        if self.binomial:return self.M*d
        if l>0 and h<1:
            return self.M*d/(4*min(l*(1-l),h*(1-h)))
        # Global endpoint fallback: bound total derivative of normalized
        # Bernstein monomials by sum |u'_i| / Z.
        return d*self.M*(2**(self.M-1))*sum(self.w)/min(self.w[0],self.w[-1])

    def verify_contact(self,P,p,f):
        """Verify global optimality via an ordered stationary TV witness."""
        P=self._P(P);p=F(p);Q=self.q(p); f=tuple(map(F,f))
        if len(f)!=len(P) or any(not 0<=v<=1 for v in f):
            raise ValueError("wrong witness")
        if P==Q:
            return {"cost":F(0),"kappa":None,"density":Q}
        if not 0<p<1 or any((a>b and u!=1) or (a<b and u!=0)
                              for a,b,u in zip(P,Q,f)) or self._slope(Q,f)!=0:
            raise ValueError("not a stationary active TV witness")
        u=sum(a*b for a,b in zip(Q,f))
        I=[i for i,v in enumerate(f) if v>u]
        if not I or any(f[i]<u for i in range(I[0],I[-1]+1)):
            raise ValueError("positive residual of the witness is not an interval")
        left=[i for i in range(I[0]) if f[i]<u]
        right=[i for i in range(I[-1]+1,len(f)) if f[i]<u]
        if not left or not right:raise ValueError("witness lacks both negative tails")
        a=F(self.t[left[-1]]+self.t[I[0]],2)
        b=F(self.t[I[-1]]+self.t[right[0]],2)
        kappa=-sum(z*(v-u)*(t-a)*(t-b) for z,v,t in zip(Q,f,self.t))
        if kappa<=0:raise ArithmeticError("strict curvature required")
        return {"cost":tv(P,Q),"kappa":kappa,"thresholds":(a,b),
                "component_tv_squared_constant":kappa/(4*self.M**2),"density":Q}

    def project(self,P,bits=45):
        """Rational bisection, exact contact when hit, else certified value box."""
        P=self._P(P)
        if not self.rel_log_concave(P):
            raise ValueError("requires relative log-concavity with interval support")
        if type(bits) is not int or bits<0:
            raise ValueError("nonnegative bisection count required")
        if P[0]==1:return {"parameter":(F(0),F(0)),"value":(F(0),F(0)),"contact":None}
        if P[-1]==1:return {"parameter":(F(1),F(1)),"value":(F(0),F(0)),"contact":None}
        a,b=F(0),F(1)
        for j in range(bits+1):
            m=(a+b)/2
            C=self._block(P,m)
            if C["kind"]=="optimal":
                V=self.verify_contact(P,m,C["f"])
                return {"parameter":(m,m),"value":(V["cost"],V["cost"]),
                        "contact":C["f"],"kappa":V["kappa"],"certificate":V}
            if j==bits:break
            if C["kind"]=="right":a=m
            else:b=m
        z=tv(P,self.q(m));e=self._interval_error(a,b,m)
        return {"parameter":(a,b),"value":(max(F(0),z-e),z),
                "contact":None,"upper_parameter":m}



def mixture_audit(model,P,p,f,mixture):
    """For a nontrivial rational contact, audit the uniform mixture-TV margin."""
    V=model.verify_contact(P,p,f)
    if V["kappa"] is None:
        raise ValueError("this curvature certificate requires nonzero distance")
    Q=V["density"]; rows=[]; total=F(0)
    for weight,x in mixture:
        z=F(weight)
        if z<0:raise ValueError("negative mixing mass")
        rows.append((z,model.q(x)));total+=z
    if total!=1:raise ValueError("mixing weights must sum to 1")
    M=tuple(sum((v*R[i] for v,R in rows),F(0)) for i in range(len(Q)))
    excess=tv(P,M)-V["cost"]
    gap=sum((F(w)*(a-b) for w,a,b in zip(f,Q,M)),F(0))
    structural=V["component_tv_squared_constant"]*sum(
        (v*tv(Q,R)**2 for v,R in rows),F(0))
    if not 0<=structural<=gap<=excess:
        raise ArithmeticError("mixture certificate calculation failed")
    return {"observed_excess":excess,"dual_gap":gap,"curvature_floor":structural}
