"""Author replay for #584. Put next to design_stability.py."""
from fractions import Fraction as F
from itertools import combinations,product
from design_stability import thresholds,audit,fano_one_state_gap


def mk(m,r,blocks):
    """Exact 2-design polynomial cover; retain only masks of size <=3."""
    C=F(r*(r-1),m*(m-1))
    w=F(1,m)
    a={tuple(S):w for S in blocks}
    triples={J for S in a for J in combinations(S,3)}
    a.update({J:F(0) for J in combinations(range(m),3) if J not in triples})
    out={S:{():v} for S,v in a.items()}
    for J in combinations(range(m),3):
        edges=[S for S in a if set(J)<=set(S)]
        for S in edges:
            out[S][J]=2*a[S]   # P_2(3)=1, plus the baseline allocation a[S]
        v=C-sum(a[S] for S in edges)
        assert v>=0
        top=edges[0]
        out[top][J]+=v
    return out


def plane(p):
    pts=[v for v in product(range(p),repeat=3) if next((x for x in v if x),0)==1]
    return tuple(tuple(i for i,x in enumerate(pts) if sum(a*b for a,b in zip(x,y))%p)
                 for y in pts)


def check_good(p):
    m,r=p*p+p+1,p*p
    W=mk(m,r,plane(p))
    th=thresholds(m,r)
    assert th["alpha"]==F(p,m) and th["intersection"]==1
    A=audit(m,r,W,0)
    assert A["face_errors"]==(0,0,0,0) and A["gram_row_error"]==0
    # Perturb massively many local masks (positive), alongside a small support.
    e=th["snap"]/2
    t=e*min(th["H"])/20
    B={S:{J:f*(1+e/4) for J,f in vals.items()} for S,vals in W.items()}
    full=next(S for S in B if len(S)==r)
    B[full][(full[0],)]=t
    B[full][full[:2]]=t
    B[full[:-1]]={():t}
    got=audit(m,r,B,e)
    assert got["complements"]==A["complements"]
    assert min(got["weights"])>F(1,2*m)
    assert 0<got["gram_row_error"]<=th["L"]*e
    return sum(1 for k in range(4) for _ in combinations(range(m),k))*2


def main():
    cnt=sum(check_good(p) for p in (2,3,5))
    print(cnt,"exact/perturbed face evaluations across finite plane orders 2,3,5")
    W=mk(7,4,plane(2))
    line=next(S for S in W if len(S)==3)
    W.pop(line)
    assert audit(7,4,W,0,triples=False)["face_errors"]==(0,0,0)
    try:
        audit(7,4,W,F(1,3000),triples=True)
    except ValueError as err:
        assert "face size 3" in str(err)
    else:
        raise AssertionError("a missing triple should not pass three-face test")
    Z=thresholds(8,4)
    assert Z["intersection"]==F(12,7) and Z["nonintegral"]>0
    C,N,R,e,T=fano_one_state_gap()
    assert C==7690437193668 and N==C+1
    assert 1-C*(1-R)==F(1,2)
    assert e==F(1,3000) and T["snap"]==F(1,2628) and T["tuple_tol"]==F(1,11)
    assert 2*T["k"]*e<F(1,4*7)
    print("deleted triple control, nonintegral intersection, robust one-state boundary")

if __name__=="__main__":
    main()
