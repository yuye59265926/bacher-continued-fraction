"""Author exact replay #695/A218."""
from fractions import Fraction as Q
from itertools import product
try:
    import t_tool_2026_actual_tail_depth as T
except ModuleNotFoundError:
    from importlib.util import spec_from_file_location,module_from_spec
    from pathlib import Path
    spec=spec_from_file_location("t-tool-2026-actual-tail-depth",
        Path(__file__).with_name("t-tool-2026-actual-tail-depth.py"))
    T=module_from_spec(spec)
    spec.loader.exec_module(T)

def main():
    inv=signs=logs=cf=0
    d,c=Q(1,8),Q(3,8)
    for k in (1,2,3,5):
        P=lambda x:d+(c-d)/(1+x)**k
        for w,X in product((Q(1,2),Q(1,17),Q(1,113)),(Q(0),Q(5,17),Q(3),Q(77,5),Q(100))):
            target=P(X)
            lo,hi=T.depth_bracket(P,w,d,target,target)
            assert lo<=w*X<=hi
            inv+=1
        for n,dep in product(range(9,26),(Q(1,30),Q(30))):
            w=Q(1,2**n);rho=Q(1,8);sigma=Q(5,24) # sum d/c=1/3
            t=rho*w
            r=sigma*w*(1+w**k)
            assert T.event_sign(P,w,t,r,c,dep)==(1 if dep>1 else -1)
            target=T.event_target_bounds(w,t,r,c)
            lo,hi=T.depth_bracket(P,w,d,*target)
            assert (hi<dep if dep>1 else lo>dep)
            signs+=1
        # Analytic log examples at dyadic X: 1/2 < log(2) < 1 suffices.
        for n in range(9,36):
            w=Q(1,2**n)
            minus_hi=2*w**k/n
            plus_lo=n*w**k/2
            excess=w**k/2
            assert minus_hi<excess<plus_lo
            logs+=1
    # Exact finite continued-fraction checks with rational complete quotient.
    # The asymptotic e^q construction is proved by hand, not simulated.
    for seq in [(1,3,2),(1,2,4,3),(1,4,7,3),(1,2,6,5),(1,5,2,7)]:
        pn,qn,po,qo=1,0,0,1
        for A in seq:
            pn,qn,po,qo=A*pn+po,A*qn+qo,pn,qn
        A=4
        Pn,Qn=A*pn+po,A*qn+qo
        theta=(pn*(A+Q(1,3))+po)/(qn*(A+Q(1,3))+qo)
        e=abs(qn*theta-pn)
        assert Q(1,qn+Qn)<e<Q(1,Qn)
        assert abs(pn*Qn-Pn*qn)==1
        for n in range(qn,Qn):
            m=(n*theta).numerator//(n*theta).denominator
            assert min(abs(n*theta-m),abs(n*theta-(m+1)))>=e
            cf+=1
    # Targets may be irrational when p=2; verify conservative enclosure.
    lo,hi=T.event_target_bounds(Q(1),Q(1,8),Q(1,9),c,2)
    q2=c*c*(Q(1,8)**2+Q(1,9)**2)
    assert lo*lo<=q2<=hi*hi
    print(f"exact inverse brackets={inv}; actual depth-side tests={signs}; "
          f"same-power log sign brackets={logs}; finite convergent comparisons={cf}")
if __name__=="__main__":
    main()
