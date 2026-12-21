"""A333: round-limited robust three-piece convex recovery from exact rationals.
Give both true end lines. Oracle takes a tuple of x's and returns a tuple
of potentially adversarial values with error <= eps/100. Stdlib only.
"""
from dataclasses import dataclass
from fractions import Fraction as F


def Q(x):
    if not isinstance(x,(int,F)):
        raise TypeError("int/Fraction required, not float")
    return F(x)


def align(left,right):
    a,p=map(Q,left)
    b,q=map(Q,right)
    if b<=a:
        raise ValueError("end slopes must increase")
    t=(p-q)/(b-a)
    if not 0<t<1:
        raise ValueError("end-line intersection must lie inside interval")
    return (a,p),(b,q),t,b-a


@dataclass(frozen=True)
class Hinge:
    left:tuple
    right:tuple
    turn:F
    height:F
    offset:F

    @property
    def width_slope(self):
        return self.right[0]-self.left[0]

    def __call__(self,x):
        x=Q(x)
        a,p=self.left
        b,q=self.right
        start=a*x+p
        return max(start,b*x+q,start+self.height+self.offset*(x-self.turn))

    def sites(self):
        T={F(0),F(1),self.turn}
        if self.height>0:
            if self.offset>0:
                T.add(max(F(0),self.turn-self.height/self.offset))
            if self.offset<self.width_slope:
                T.add(min(F(1),self.turn+self.height/(self.width_slope-self.offset)))
        return T


def sup_distance(f,g):
    """Exact sup distance for Hinge objects by the joint kink partition."""
    return max(abs(f(x)-g(x)) for x in f.sites()|g.sites())


def jmax(T,W,e):
    j=0
    while 16*W*T>e:
        j+=1
        T/=2
    return j


def integer_root_ceiling(N,r):
    lo,hi=1,max(1,N)
    while hi>lo:
        m=(lo+hi)//2
        if m**r>=N:
            hi=m
        else:
            lo=m+1
    return lo


@dataclass(frozen=True)
class Scan:
    estimate:Hinge
    rounds:tuple
    levels:tuple
    selected:tuple


def robust_rounds(oracle,left,right,eps,round_limit):
    """oracle(batch)->responses. Returns estimate, exact transcript, grid sizes.
    Guarantees sup error <= eps on the specified <=3-piece class, for the
    pointwise absolute error bound eps/100 and supplied true endpoint lines.
    """
    A,B,t,W=align(left,right)
    eps=Q(eps)
    if eps<=0 or type(round_limit) is not int or round_limit<1:
        raise ValueError("need eps>0 and a positive integer round limit")
    base=Hinge(A,B,t,F(0),F(0))
    T=(t,1-t)
    eta=eps/100
    J=tuple(jmax(v,W,eps) for v in T)
    if W*min(T)<=eps/2:
        return Scan(base,(),J,())
    R=min(round_limit,max(1,(max(J)-1).bit_length()))
    P=max(2,integer_root_ceiling(max(J),R))
    bracket=[[0,v] for v in J]
    cache={}
    ledger=[]
    ht=None
    for rnd in range(R):
        grid=[]
        pending=[t] if rnd==0 else []
        for side in (0,1):
            a,b=bracket[side]
            pts=sorted({a+(b-a)*i//P for i in range(1,P)}-{a,b})
            need=pts+([b] if rnd==0 else [])
            for j in need:
                d=T[side]/(1<<j)
                x=t-d if side==0 else t+d
                if x not in cache:
                    pending.append(x)
            grid.append(pts)
        if pending:
            raw=tuple(map(Q,oracle(tuple(pending))))
            if len(raw)!=len(pending):
                raise ValueError("oracle result length mismatch")
            ledger.append(tuple(zip(pending,raw)))
            cache.update((x,y-base(x)) for x,y in zip(pending,raw))
        if rnd==0:
            ht=cache[t]
            if ht<=eps/2:
                return Scan(base,tuple(ledger),J,())
        for side in (0,1):
            a,b=bracket[side]
            last=a
            for j in grid[side]+[b]:
                d=T[side]/(1<<j)
                x=t-d if side==0 else t+d
                if j==b or cache[x]>ht/2:  # old right endpoint remains YES
                    bracket[side]=[last,j]
                    break
                last=j
        if all(v-u==1 for u,v in bracket):
            break
    if any(v-u!=1 for u,v in bracket):
        raise AssertionError("round invariant broken")
    selected=[]
    for side in (0,1):
        j=bracket[side][1]
        d=T[side]/(1<<j)
        x=t-d if side==0 else t+d
        selected.append((d,side,cache[x],j))
    d,side,z,j=max(selected,key=lambda a:a[0])
    m=(ht-z)/d
    s=min(W,max(F(0),m if side==0 else W-m))
    h=max(F(0),min(ht,s*T[0],(W-s)*T[1])-eta)
    return Scan(Hinge(A,B,t,h,s),tuple(ledger),J,tuple(selected))


def lower_pairs(eps,eta=None):
    """Fixed normalized endpoints. Returns disjoint distinguishing windows
    (lo,hi) expressed as LEFT distances from t=1/2, and pairs of valid hinges.
    """
    e=Q(eps)
    eta=e/100 if eta is None else Q(eta)
    if e<=0 or not 0<eta<=e/100:
        raise ValueError("require 0<eta<=eps/100")
    h=8*e
    gam=eta/h
    lim=min(F(1,4),gam/4)
    xi=h/lim
    jump=4/gam
    A,B=(F(0),F(0)),(F(1),-F(1,2))
    out=[]
    while 2*xi<=F(1,4):
        f=Hinge(A,B,F(1,2),h,h/xi)
        g=Hinge(A,B,F(1,2),h,h/(2*xi))
        out.append((gam*xi,2*xi,f,g))
        xi*=jump
    return tuple(out)


def quantized_reply(f,x,eta):
    """A legal adversarial response, with <= 1+h/(2*eta)+1 symbols per query."""
    eta=Q(eta)
    if eta<=0:
        raise ValueError("eta must be positive")
    x=Q(x)
    base=Hinge(f.left,f.right,f.turn,F(0),F(0))
    background=base(x)
    R=f(x)-background
    return background+2*eta*((R+eta)//(2*eta))


if __name__=="__main__":
    A,B=(F(0),F(0)),(F(1),-F(1,2))
    eps=F(1,2**100)
    f=Hinge(A,B,F(1,2),8*eps,F(1,2**48))
    for k in (1,2,3,9):
        z=robust_rounds(lambda X:tuple(quantized_reply(f,x,eps/100) for x in X),
                        A,B,eps,k)
        print("allowed rounds",k,"used",len(z.rounds),
              "queries",sum(map(len,z.rounds)),"error/eps",float(sup_distance(f,z.estimate)/eps))
