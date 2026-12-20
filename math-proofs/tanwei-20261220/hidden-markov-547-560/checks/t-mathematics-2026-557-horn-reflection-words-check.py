"""Author replay for #557; requires horn_reflection_words.py, pair_feature_refresh.py and de_refresh_period.py."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from horn_reflection_words import (horn_margin,horn_witness,threshold_bracket,
                                  passes_all_centers,words)
from pair_feature_refresh import five_cycle_data,lift
from de_refresh_period import de_refresh


def original(D):
    p=tuple(tuple(sum(r) for r in a) for a in D)
    @lru_cache(None)
    def w(v):
        if not v:return Q(1)
        if len(v)==1:return sum(p[v[0]])
        if len(v)==2:return p[v[0]][v[1]]
        a,b,c=v[-3:]
        return w(v[:-1])*D[b][a][c]/p[a][b]
    return w


def reflection_replay(t,n,center):
    D,L,_=five_cycle_data()
    p=original(D)
    W=words(center,n)
    A=horn_margin(t,n)
    d=A["ratio"]+Q(1,25)
    m=5
    for i,j in product(range(m),repeat=2):
        w=W[i][::-1]+(center,)+W[j]
        G=de_refresh(p,w,t)
        C=5*D[center][i][j]-Q(1,25)
        assert G==A["observed_scale"]*(C+d*d)
    H=tuple(tuple(-1 if (i-j)%5 in (1,4) else 1 for j in range(5)) for i in range(5))
    actual=sum(H[i][j]*de_refresh(p,W[i][::-1]+(center,)+W[j],t)
               for i,j in product(range(5),repeat=2))
    assert actual==A["observed_margin"]


def face_rigidity_control():
    U=tuple(tuple(2 if i==j else int((i-j)%5 in (1,4)) for j in range(5)) for i in range(5))
    A=tuple(tuple(sum(row[i]*row[j] for row in U)*Q(1,5) for j in range(5)) for i in range(5))
    assert A[0]==(Q(6,5),Q(4,5),Q(1,5),Q(1,5),Q(4,5))
    assert sum(A[i][i] for i in range(5))==6*sum(A[i][(i+2)%5] for i in range(5))==6


def main():
    lo,hi=threshold_bracket(48)
    assert lo==Q(178162312543499,2**48) and hi-lo==Q(1,2**48)
    assert passes_all_centers(lo) and not passes_all_centers(hi)
    assert horn_witness(Q(79,125),100)["depth"] is None
    for t,n,a in ((Q(633,1000),14,0),(Q(6331,10000),12,4),(Q(16,25),4,2)):
        assert horn_witness(t,n,a)["depth"]==n and horn_margin(t,n-1)["normalized_margin"]>=0
        reflection_replay(t,n,a)
        print("refresh, Horn depth, normalized margin sign:",t,n,-1)
    # On the passing side all five-by-five probe entries are again rechecked.
    reflection_replay(Q(79,125),7,1)
    D,L,_=five_cycle_data()
    M=lift(D,L,lo)
    assert len(M["pi"])==50 and all(p>0 for row in M["P"] for p in row)
    S=M["states"];Qp=M["residual"]
    assert all(Qp[i][j]>0 for i,s in enumerate(S) for j,t in enumerate(S) if s[1]==t[0])
    face_rigidity_control()
    print("PASS 48-bit cutoff, 100 observed entries, positive-overlap residual lift, Horn face")


if __name__=="__main__":
    main()
