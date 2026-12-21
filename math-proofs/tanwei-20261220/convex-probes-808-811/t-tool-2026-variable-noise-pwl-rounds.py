"""A334: variable-noise/tolerance/round robust convex 3-piece probing.
Requires A333 t-tool-2026-noisy-convex-ramp-rounds.py next to this file.
The oracle takes a tuple and returns exact rational approximate values.
"""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

B=run_path(str(Path(__file__).with_name("t-tool-2026-noisy-convex-ramp-rounds.py")))
Q,Hinge,Scan,align,root=(B[k] for k in ("Q","Hinge","Scan","align","integer_root_ceiling"))


def _height(h,s,W,T,eta):
    return max(F(0),min(h,s*T[0],(W-s)*T[1])-eta)


def _choose_s(x,W):
    return min(W,max(F(0),x))


def coarse_level(T,W,e,ratio):
    j=0
    while 16*W*T>e:
        T/=ratio
        j+=1
    return j


def variable_rounds(oracle,left,right,eps,eta,round_limit):
    """Guarantee eps sup error given 0<=eta<=eps/100 and true endpoint lines.
    Low-noise shortcut uses an exact two-point panel with no adaptive step.
    """
    A,B1,t,W=align(left,right)
    e,eta=Q(eps),Q(eta)
    if e<=0 or not 0<=eta<=e/100 or type(round_limit) is not int or round_limit<1:
        raise ValueError("invalid tolerance/noise/round limit")
    T=(t,1-t)
    base=Hinge(A,B1,t,F(0),F(0))
    if W*min(T)<=e/2:
        return Scan(base,(),(0,0),())
    def ask(points):
        out=tuple(map(Q,oracle(points)))
        if len(out)!=len(points):
            raise ValueError("wrong response count")
        return out
    if eta<=e*e/(128*W):
        d=e/(16*W)
        x=t-d
        obs=ask((t,x))
        ht,z=obs[0]-base(t),obs[1]-base(x)
        row=(tuple(zip((t,x),obs)),)
        if ht<=e/2:
            return Scan(base,row,(0,0),())
        s=_choose_s((ht-z)/d,W)
        h=_height(ht,s,W,T,eta)
        return Scan(Hinge(A,B1,t,h,s),row,(0,0),((d,0,z,-1),))
    ratio=max(2,e//(64*eta))
    J=tuple(coarse_level(u,W,e,ratio) for u in T)
    R=min(round_limit,max(1,(max(J)-1).bit_length()))
    P=max(2,root(max(J),R))
    bracket=[[0,j] for j in J]
    cache={}
    ledger=[]
    ht=None
    def point(side,j):
        d=T[side]/ratio**j
        return t-d if side==0 else t+d
    for rnd in range(R):
        grid=[]
        pending=[t] if rnd==0 else []
        for side,(a,b) in enumerate(bracket):
            pts=sorted({a+(b-a)*i//P for i in range(1,P)}-{a,b})
            grid.append(pts)
            for j in pts+([b] if rnd==0 else []):
                x=point(side,j)
                if x not in cache:
                    pending.append(x)
        if pending:
            pts=tuple(pending)
            obs=ask(pts)
            ledger.append(tuple(zip(pts,obs)))
            cache.update((x,y-base(x)) for x,y in zip(pts,obs))
        if rnd==0:
            ht=cache[t]
            if ht<=e/2:
                return Scan(base,tuple(ledger),J,())
        for side,(a,b) in enumerate(bracket):
            last=a
            for j in grid[side]+[b]:
                if j==b or cache[point(side,j)]>ht/2:
                    bracket[side]=[last,j]
                    break
                last=j
        if all(b-a==1 for a,b in bracket):
            break
    if any(b-a!=1 for a,b in bracket):
        raise AssertionError("broken scale bracket")
    chosen=[(T[side]/ratio**j,side,cache[point(side,j)],j)
            for side,(_,j) in enumerate(bracket)]
    d,side,z,j=max(chosen,key=lambda row:row[0])
    m=(ht-z)/d
    s=_choose_s(m if side==0 else W-m,W)
    h=_height(ht,s,W,T,eta)
    return Scan(Hinge(A,B1,t,h,s),tuple(ledger),J,tuple(chosen))


def sparse_width_pack(eps,eta):
    """Normalized t=1/2, W=1 packing for the uniform lower bound.
    The returned tuple may be empty in the low-noise constant region.
    """
    e,eta=Q(eps),Q(eta)
    if e<=0 or not 0<eta<=e/100:
        raise ValueError("packing needs 0<eta<=eps/100")
    h=8*e
    gamma=eta/h
    G=4/gamma
    ell=4*h/gamma
    A,C=(F(0),F(0)),(F(1),-F(1,2))
    out=[]
    while ell<=F(1,4):
        out.append(Hinge(A,C,F(1,2),h,h/ell))
        ell*=G
    return tuple(out)


def saturated_reply(f,x,eta):
    """Admissible on sparse_width_pack, with <=3 ordered symbols at any point."""
    x,eta=Q(x),Q(eta)
    if f.left!=(0,0) or f.right!=(1,-F(1,2)) or f.turn!=F(1,2):
        raise ValueError("use normalized sparse_width_pack")
    if not (0<eta and f.height>2*eta and 0<f.offset<=eta/(4*f.height)):
        raise ValueError("cadence bound violated")
    if x>=f.turn:
        return max(x-f.turn,f.height)
    y=f(x)
    if y<=eta:
        return F(0)
    if y>=f.height-eta:
        return f.height
    return y


def single_point_collision(x):
    """Two fixed-end 3-piece functions agreeing exactly at arbitrary x in [0,1]."""
    x=Q(x)
    if not 0<=x<=1:
        raise ValueError("point outside domain")
    A,C=(F(0),F(0)),(F(1),-F(1,2))
    t=F(1,2)
    return tuple(Hinge(A,C,t,F(1,8)+m*(t-x),F(1,2)+m) for m in (-F(1,32),F(1,32)))


if __name__=="__main__":
    e=F(1,2**120)
    A,C=(F(0),F(0)),(F(1),-F(1,2))
    f=Hinge(A,C,F(1,2),8*e,F(1,2**55))
    for eta in (e/100,e/2**24,e/2**90,e*e/128,F(0)):
        z=variable_rounds(lambda xs:tuple(f(x)+eta for x in xs),A,C,e,eta,1)
        print("noise / eps",eta/e,"queries",sum(map(len,z.rounds)),
              "error/eps",float(B["sup_distance"](f,z.estimate)/e))
