"""Author replay #555. Requires slack_refresh.py and fixed_factor_minorization.py."""
from fractions import Fraction as Q
from itertools import product
from slack_refresh import repair,shifted,compile_dd,kkt,asymmetric,symmetric,canonical,psd
from fixed_factor_minorization import model,canonical as oldcanonical,verify_flow


def weight(M,t,w):
    I=tuple(tuple(i for i,b in enumerate(M["labels"]) if a==b) for a in range(len(M["triples"])))
    state=tuple(M["pi"][i] for i in I[w[0]])
    for a,b in zip(w,w[1:]):
        state=tuple(sum(q*(M["P"][i][j]-t*M["pi"][j]) for i,q in zip(I[a],state))
                    for j in I[b])
    return sum(state)


def negative_period(X,t):
    M,C=X["model"],X["period"]["cycle"]
    for k in range(1,100):
        w=(C[0],)+(C[1:]+(C[0],))*k
        if weight(M,t,w)<0:
            return len(w)
    raise AssertionError("no negative periodic word through the test budget")


def full_rank_periods():
    for m in (3,5,8):
        X=symmetric(m);M=X["model"]
        assert M["alpha"]==Q(1,4) and X["period"]["discriminant_derivative"]<0
        assert all(T[i][i]>0 and psd(tuple(tuple(T[i][j]-(Q(1,10**6) if i==j else 0)
                                               for j in range(m)) for i in range(m)))
                   for T in M["triples"] for i in range(m))
        assert all(v>0 for A in M["triples"] for row in A for v in row)
        print("m, symmetric optimum, near-boundary negative period length:",
              m,M["alpha"],negative_period(X,Q(1,4)+Q(1,10000)))
    X=asymmetric();M=X["model"]
    assert M["alpha"]==X["kkt_optimum"]==Q(1,4)
    assert X["period"]["discriminant_derivative"]==-Q(6125,57982058496)
    print("asymmetric four, optimum, near-boundary negative period length:",
          M["alpha"],negative_period(X,Q(1,4)+Q(1,10000)))
    return 4


def repair_control():
    a,w=Q(3,10),Q(1,4)
    center=(Q(1,3),)*3
    ray=tuple(tuple((1+2*a)/3 if j==i else (1-a)/3 for j in range(3)) for i in range(3))
    F=tuple([(Q(1-w,3),center)]+[(w/9,r) for r in ray] for a in range(3))
    M=canonical(F)
    pi,E,R=M["pi"],tuple(tuple(Q(i==b) for b in range(3)) for i in M["labels"]),M["rays"]
    B=model(pi,E,R)
    z=(Q(-1,3),1,1,1)*3
    D=oldcanonical(B)
    t=Q(63,400)
    C=tuple(tuple(D[x][y]+t*pi[x]*pi[y]*z[x]*z[y] for y in range(len(pi))) for x in range(len(pi)))
    assert verify_flow(B,C,Q(259,400))
    X=repair(F)
    assert X["fixed_factor_upper"]==Q(259,400)
    N=compile_dd(X)
    assert N["alpha"]==Q(169,256) and N["triples"]==M["triples"]
    opt=symmetric(3,Q(3,20))["model"]
    assert opt["triples"]==N["triples"] and opt["alpha"]==Q(289,400)
    print("rank-three fixed, repaired, true optimal floors:",
          X["fixed_factor_upper"],N["alpha"],opt["alpha"])


def horn_boundary():
    m=5
    S=tuple(tuple(Q(1) if i==j else Q(3,5) if (i-j)%m in (1,4) else Q(1,20)
                  for j in range(m)) for i in range(m))
    assert psd(S)
    C=tuple(tuple((S[i][j]-Q(23,50))/4600 for j in range(m)) for i in range(m))
    D=(tuple(tuple((Q(1,25)+C[i][j])/5 for j in range(m)) for i in range(m)),)*m
    X=shifted(D,((Q(19,100),)*m,)*m)
    assert all(X["dnn"]) and not any(X["cp_certified"])
    shifted_slice=X["shifted"][0]
    assert shifted_slice==tuple(tuple(S[i][j]/4600 for j in range(m)) for i in range(m))
    H=tuple(tuple(-1 if (i-j)%m in (1,4) else 1 for j in range(m)) for i in range(m))
    pairing=sum(H[i][j]*shifted_slice[i][j] for i,j in product(range(m),repeat=2))
    assert pairing==-Q(1,9200)
    print("5-label DNN-only floor candidate, Horn pairing:",Q(361,400),pairing)


if __name__=="__main__":
    assert full_rank_periods()==4
    repair_control()
    horn_boundary()
    print("PASS four full-rank spectra, repaired fixed factors, and n=5 obstruction")
