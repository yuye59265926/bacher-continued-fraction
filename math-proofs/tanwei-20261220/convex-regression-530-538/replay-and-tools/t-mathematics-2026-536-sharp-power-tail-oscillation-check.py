"""Author exact rational replay for #536. Put A59 beside this file as
power_jet_envelope.py. The proof treats real p>2 and infinite blocks;
the script samples large lazy integer-p blocks, then verifies finite jets.
"""
from contextlib import redirect_stdout
from fractions import Fraction as Q
from io import StringIO
from itertools import permutations
import json
import sys

from power_jet_envelope import PowerJetEnvelope, main


def ceildiv(a,b):
    return (a+b-1)//b


def construct(p):
    c=Q(1,2**(p+4))
    eps=c/(128*(p+1))
    eta=c/32
    records=[((Q(0),Q(0)),Q(0),(Q(0),Q(0)))]
    tags=[None]
    algebra=0
    for k in (3,4,5,7,10,20):
        r=Q(1,2**(2*k))
        N=2**ceildiv(k*p,p-2)
        amp=eps*Q(1,2**k)/N
        js=sorted({0,1,2,N//2-1,N//2,N//2+1,N-2,N-1,N})
        assert amp<=eps*r and amp**p<=eps**p*r**p/N**2
        assert (2*N*amp)**2==4*eps*eps*r   # the complete block length witness
        for j in js:
            y=r*(1+Q(j,N)); z=(-1 if j%2 else 1)*amp
            x=y**p
            rate=p*y**(p-1)/(1-y)
            records.append(((y,z),x,(p*y**(p-1),-rate*z)))
            tags.append((k,j))
        algebra+=1
    return PowerJetEnvelope(p,eta,records),tags,c,eps,algebra


def direct_checks(p):
    f,tags,c,eps,algebra=construct(p)
    records=f.records
    grad_and_time=[]
    jet=normal=evals=0
    for k,((y,z),x,grad_h) in enumerate(records):
        h,acts=f.evaluate((y,z),require_valid=False)
        assert h==x and acts==(k,)
        evals+=1
        assert x*x+y*y+z*z<1
        rate=p*y**(p-1)/(1-y)
        a=[]
        for sigma in (0,1):
            t=(x+sigma)*rate/(1-x*rate)
            h_exp=2*p-1 if not sigma else p-1
            assert p*y**h_exp<=t<=8*p*y**h_exp
            grad=(x+sigma+t*x,t*(y-1),t*z)
            assert (grad[0],-grad[0]*grad_h[0],-grad[0]*grad_h[1])==grad
            a.append((t,grad))
        grad_and_time.append(a)
    assert next(f.conflicts(),None) is None
    for i,j in permutations(range(len(records)),2):
        (y,z),x,_=records[i]
        (w,v),q,_=records[j]
        dy,dz=w-y,v-z
        M=max(y,w)
        base=M**(p-2)*dy*dy
        D=q-x-p*y**(p-1)*dy
        assert D>= c*base
        assert f.margin(i,j)>=c*base/2>0
        if tags[i] is not None and tags[j] is not None and tags[i][0]==tags[j][0]:
            if abs(tags[i][1]-tags[j][1])==1:
                assert abs(dz)==2*abs(z)==2*abs(v)
        else:
            assert 2*abs(dy)>=M
        for case in (0,1):
            ti,grad=grad_and_time[i][case]
            tj,_=grad_and_time[j][case]
            assert (ti<tj)==(y<w)
            dot=grad[0]*(q-x)+grad[1]*dy+grad[2]*dz
            assert dot>=grad[0]*f.eta*(abs(dy)**p+abs(dz)**p)
            normal+=1
        jet+=1
    return len(records),jet,normal,evals,algebra


def tool_and_boundary():
    valid=PowerJetEnvelope(3,Q(1,2),[((0,),0,(0,)),((1,),1,(2,))])
    weak=PowerJetEnvelope(3,1,[((0,),0,(0,)),((1,),Q(1,2),(1,))])
    assert list(weak.conflicts())==[(0,1,Q(-1,2)),(1,0,Q(-1,2))]
    assert list(valid.conflicts())==[]
    assert valid.evaluate([Q(1,3)]) == (Q(1,54),(0,))
    coeff=valid.euclidean_midpoint_lower()
    n=0
    for a in range(-12,13):
        for b in range(-12,13):
            x,y=Q(a,6),Q(b,7)
            mid=valid.evaluate([(x+y)/2])[0]
            mean=(valid.evaluate([x])[0]+valid.evaluate([y])[0])/2
            assert mean-mid>=coeff*abs(x-y)**3
            n+=1
    # In the p=2 attempt, changing N never reduces this ratio, whereas
    # in the genuine p>2 construction the p-cost can be paid by N.
    eps=Q(1,10**4)
    p2=0
    for k in range(20,30):
        R=Q(1,2**(2*k))
        for N in (1,16,2**k,2**(5*k)):
            dy=R/N
            amp=eps*Q(1,2**k)/N
            assert amp**2/dy**2==eps**2/R>1
            p2+=1
    argv=sys.argv
    variants=[
      (["3","1/2","[[[0],0,[0]],[[1],1,[2]]]","[\"1/3\"]"],"consistent","1/54"),
      (["3","1","[[[0],0,[0]],[[1],\"1/2\",[1]]]"],"conflict","-1/2")
    ]
    try:
        for args,status,exact in variants:
            sys.argv=["power_jet_envelope.py",*args]
            buf=StringIO()
            with redirect_stdout(buf):
                main()
            observed=json.loads(buf.getvalue())
            assert observed["status"]==status
            assert observed["value" if status=="consistent" else "margin"]==exact
    finally:
        sys.argv=argv
    return n,p2,len(variants)


if __name__=="__main__":
    totals=tuple(map(sum,zip(*(direct_checks(p) for p in (3,4,5,8,16)))))
    midpoint,p2,cli=tool_and_boundary()
    print("%d sampled jets; %d ordered jet comparisons; %d normal/time checks; %d active-site evaluations; %d full-block budgets" % totals)
    print(f"{midpoint} midpoint comparisons; {p2} p=2 boundary checks; {cli} CLI cases")
