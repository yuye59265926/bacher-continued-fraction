"""A332: sharp convex-PWL probing with one or two endpoint slopes unknown.
Standard library; keep A331 (t-tool-2026-exact-pwl-value-probes.py) alongside.
Rational exact oracle, no piece-count advice, no robustness-to-noise guarantee.
"""
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

B=run_path(str(Path(__file__).with_name("t-tool-2026-exact-pwl-value-probes.py")))
Q,value,env,inter,Recovery=(B[k] for k in ("Q","value","envelope","crossing","Recovery"))


def reflect(line):
    m,b=line
    return (-m,m+b)


def endpoint_recover(oracle,*,slope_bounds,endpoint_values=None,
                     left_line=None,right_line=None,max_calls=None):
    """Recover given slope_bounds and optional true line on either side.
    Endpoint values are supplied free or actually queried, except a known true
    end line gives that endpoint for free. Retains full exact query ledger.
    """
    u,v=map(Q,slope_bounds)
    if u>v:
        raise ValueError("inverted slope interval")
    left=tuple(map(Q,left_line)) if left_line is not None else None
    right=tuple(map(Q,right_line)) if right_line is not None else None
    ys=tuple(map(Q,endpoint_values)) if endpoint_values is not None else None
    if ys is not None:
        if len(ys)!=2:
            raise ValueError("need both endpoint values")
        if (left is not None and value(left,0)!=ys[0]
            or right is not None and value(right,1)!=ys[1]):
            raise ValueError("supplied endpoint value disagrees with true line")
    if any(line is not None and not u<=line[0]<=v for line in (left,right)):
        raise ValueError("true endpoint slope falls outside the supplied interval")
    if left is not None and right is not None:
        return B["recover"](oracle,endpoint_lines=(left,right),max_calls=max_calls)
    if right is not None:
        z=_scan(lambda x:oracle(1-x),(-v,-u),None if ys is None else ys[::-1],
                reflect(right),max_calls)
        proofs=tuple(("right-line",1-p[1],1-p[2],1-p[3],reflect(p[4]))
                     if p[0]=="line" else (p[0],1-p[1],p[2]) for p in z.proofs)
        return Recovery(tuple(reflect(line) for line in z.lines[::-1]),
                        tuple(1-t for t in z.knots[::-1]),
                        tuple((tag,1-x,y) for tag,x,y in z.queries),
                        tuple((1-x,y) for x,y in z.samples[::-1]),proofs)
    return _scan(oracle,(u,v),ys,left,max_calls)


def _scan(oracle,slope_bounds,ys,left,max_calls):
    a,b=slope_bounds
    S={}
    events=[]
    proofs=[]
    def ask(x,tag):
        x=Q(x)
        if not 0<=x<=1:
            raise ValueError("probe outside [0,1]")
        if x not in S:
            if max_calls is not None and len(events)>=max_calls:
                raise RuntimeError("call cap; no certificate")
            S[x]=Q(oracle(x))
            events.append((tag,x,S[x]))
        return S[x]
    if ys is not None:
        S[0],S[1]=ys
    if left is not None:
        S[0]=value(left,0)
    ask(F(0),"endpoint")
    ask(F(1),"endpoint")
    L,R=left or (a,S[0]),(b,S[1]-b)
    if L==R:
        return Recovery((L,),(),tuple(events),tuple(sorted(S.items())),())
    if L[0]>=R[0] or not L[0]<=S[1]-S[0]<=b:
        raise ValueError("inconsistent boundary supports")
    chain=[L]
    at=F(0)
    while True:
        L=chain[-1]
        ready=sorted(x for x,y in S.items() if at<x<1
                     and y>max(value(L,x),value(R,x)))
        if not ready:
            p=inter(L,R)
            if not at<=p<=1:
                raise ValueError("inconsistent frontier")
            z=ask(p,"end-pivot")
            if z<value(L,p):
                raise ValueError("value below support")
            if z==value(L,p):
                proofs.append(("finish",p,z))
                chain.append(R)
                break
            if not at<p<1:
                raise ValueError("strict difference at endpoint")
            ready=[p]
        u=ready[0]
        v=ready[1] if len(ready)>1 else F(1)
        m=(S[v]-S[u])/(v-u)
        h=(m,S[u]-m*u)
        if not L[0]<m<R[0]:
            raise ValueError("secant violates slope bounds")
        t=inter(L,h)
        if not at<=t<u or value(R,t)>=value(L,t):
            raise ValueError("inconsistent candidate line")
        z=ask(t,"left-test")
        if z<value(L,t):
            raise ValueError("value below support")
        if z==value(L,t):
            proofs.append(("line",t,u,v,h))
            chain.append(h)
            if v==1:
                break
            at=u
    cuts=[F(0)]+[inter(x,y) for x,y in zip(chain,chain[1:])]+[F(1)]
    if any(x>y for x,y in zip(cuts,cuts[1:])):
        raise ValueError("invalid recovered ordering")
    active=[(L,a,b) for L,a,b in zip(chain,cuts,cuts[1:]) if a<b]
    lines=tuple(z[0] for z in active)
    knots=tuple(z[2] for z in active[:-1])
    if any(env(lines,x)!=y for x,y in S.items()):
        raise ValueError("failed transcript check")
    return Recovery(lines,knots,tuple(events),tuple(sorted(S.items())),tuple(proofs))


def duplicate_second_branches(first,k,slope_bounds=(-1,1),endpoint_values=(0,0)):
    """Exact witness for both second-query sides in the no-end-line lower bound.
    Returns (shared first value,left-branch k lines,right-branch k lines).
    For a second location below first, left branch makes both observations
    same-piece; above first, right branch does. All slopes strictly interior.
    """
    x=Q(first)
    lo,hi=map(Q,slope_bounds)
    y0,y1=map(Q,endpoint_values)
    m=y1-y0
    if not 0<x<1 or type(k) is not int or k<2 or not lo<m<hi:
        raise ValueError("invalid strict lower-bound data")
    neg=m-lo
    pos=hi-m
    d=min(neg*x,pos*(1-x))/4
    abc=((-d/x,pos/2),(-neg/2,d/(1-x)))
    out=[]
    for left,right in abc:
        c=right/(right-left)
        # Place k-1 positive jumps symmetrically about c, on chosen side of x.
        rad=min(c,1-c,abs(c-x))/2
        cuts=[c+rad*F(2*j-(k-2),k-1) for j in range(k-1)]
        jump=(right-left)/(k-1)
        line=(m+left,y0)
        lines=[line]
        for t in cuts:
            line=(line[0]+jump,line[1]-jump*t)
            lines.append(line)
        assert lines[-1]==(m+right,y0-right)
        out.append(tuple(lines))
    return y0+m*x-d,out[0],out[1]


if __name__=="__main__":
    p=((F(-2,3),F(0)),(F(1,4),F(-1,5)),(F(3,5),F(-2,5)))
    y=(env(p,0),env(p,1))
    for opt in ({},{"left_line":p[0]},{"right_line":p[-1]}):
        z=endpoint_recover(lambda x:env(p,x),slope_bounds=(-1,1),endpoint_values=y,**opt)
        print(opt,"queries",len(z.queries),"lines",z.lines)
