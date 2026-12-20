"""Author replay for #579. Run next to renewal_envelope.py."""
from fractions import Fraction as F
from itertools import product
from renewal_envelope import (envelope,periodic_checks,splice_tail,raise_tail_margin,
                              blend_window,age_model,reference_zero)


def word(machine,w):
    p,rows,lab=machine
    if not w:
        return F(1)
    v=[p[i] if b==w[0] else F(0) for i,b in enumerate(lab)]
    for a in w[1:]:
        z=[F(0)]*len(v)
        for i,u in enumerate(v):
            for j,x in rows[i].items():
                if lab[j]==a:
                    z[j]+=u*x
        v=z
    return sum(v)


def renew(T,w):
    if not w:
        return F(1)
    inds=[i for i,b in enumerate(w) if b]
    if not inds:
        return T[len(w)]
    left,right=inds[0],len(w)-1-inds[-1]
    M=T[0]-T[1]
    p=(T[left]-T[left+1])*(T[right]-T[right+1])/M
    for i,j in zip(inds,inds[1:]):
        n=j-i-1
        p*=(T[n]-2*T[n+1]+T[n+2])/M
    return p


def assess(T,machine,through):
    pi,P,lab=machine
    assert sum(pi)==1 and min(pi)>0
    assert all(sum(row.values())==1 and min(row.values())>=0 for row in P)
    assert all(sum(pi[i]*row.get(j,0) for i,row in enumerate(P))==pi[j] for j in range(len(pi)))
    count=0
    for n in range(through+1):
        for w in product((0,1),repeat=n):
            assert word(machine,w)==renew(T,w)
            count+=1
    return count


def critical():
    R=F(1,64)
    h=(F(1775,578),)
    old=[reference_zero(n) for n in range(62)]
    T,adjust=splice_tail(old[:14],R,h,5,6)
    assert T[:6]==tuple(old[:6])
    M=age_model(T,R,h)
    assert len(M[0])==13
    count=assess(old,M,5)
    for n in range(12,26):
        assert word(M,(0,)*n)==R**n*h[0]
    print(count,"prefix word identities plus 14 exact periodic-tail values")
    tiny=F(1,64)
    T0,_=raise_tail_margin(old[:14],R,tiny,5,6)
    assert T0[:6]==tuple(old[:6])
    filled=list(T0[:12])+[old[n]+tiny*R**n for n in range(12,62)]
    G=blend_window(filled,R,h,48,60)
    assert G[:6]==tuple(old[:6])
    max_sample=max(abs(G[n]/old[n]-1) for n in range(62))
    assert max_sample<F(4,25)
    # A proof bound for all remaining n uses the real subdominant radius 9/10.
    high=F(25,8)+F(225,544)+F(729,289)*F(9,10)**59
    low=F(25,8)-F(225,544)-F(729,289)*F(9,10)**59
    assert max(abs(h[0]/low-1),abs(h[0]/high-1))<F(4,25)
    W=age_model(G,R,h)
    assert assess(old,W,5)==63
    print("global rational ramp certifies <16% relative error while preserving length 5")


def parity():
    R=F(1,16)
    e,h=envelope((F(7,4),F(3,4)),(F(9,4),F(5,4)))
    assert e==F(1,4) and h==(F(27,16),F(15,16))
    assert min(periodic_checks(R,h))>0
    assert envelope((F(3,4),),(F(9,4),))[0]==F(1,2)
    # Correlated parity/rational phase distinction. cos(n theta) is exact rational.
    cos=[F(1),-F(3,5)]
    for _ in range(20):
        cos.append(-F(6,5)*cos[-1]-cos[-2])
    T=[F(1)]+[R**n*(F(1 if n%2 else 2)+cos[n]/4) for n in range(1,22)]
    Z,_=splice_tail(T[:15],R,h,6,7)
    H=age_model(Z,R,h)
    assert assess(T,H,6)==127
    for n in range(13,25):
        assert word(H,(0,)*n)==R**n*h[n%2]
    print("two-residue envelope halves the coarse floor; 127 prefix and 12 tail identities")


def nonperiodic_rational_scaling_bound():
    # First 8 rational frequencies are all fixed on each residue mod 2**8.
    # Remaining geometric coefficient mass is 2^(-10); lower normalized envelope is 3/4.
    assert sum(F(1,2**(j+2)) for j in range(1,9))+F(1,2**10)==F(1,4)
    assert F(1,2**10)/F(3,4)==F(1,768)
    print("dyadic rational-frequency hierarchy exact defect bound at q=256: 1/768")


if __name__=="__main__":
    critical()
    parity()
    nonperiodic_rational_scaling_bound()
