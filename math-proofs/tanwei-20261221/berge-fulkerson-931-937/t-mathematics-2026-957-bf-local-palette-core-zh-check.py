"""#957 standard-library author replay, only the new real 26-point graph."""
from collections import Counter
from itertools import combinations, permutations, product
from functools import reduce
from pathlib import Path
from runpy import run_path
def local(f):return run_path(str(Path(__file__).with_name(f)))
A=local('t-tool-2026-bf-local-palette-core.py')
C=local('t-tool-2026-cubic-small-cycle-cuts.py')
e=A['edge'];typ=A['type5']
DIA={(1,3),(1,4),(2,4),(2,5),(3,5)}
PAIR=tuple(combinations(range(1,6),2))
XI={tuple(sorted((a,b))) for a,b in combinations(PAIR,2) if a in DIA or b in DIA}
XI|={(a,a) for a in DIA-{(3,5)}}
assert len(XI)==39

def profiles():
    for r in permutations(range(6)):
        yield {sum(1<<i for i in a):sum(1<<r[i] for i in a) for a in combinations(range(6),2)}

def partitions(I):
    if not I:yield ();return
    a,*J=I
    for W in partitions(J):
        yield ((a,),)+W
        for k,Q in enumerate(W):yield W[:k]+((a,)+Q,)+W[k+1:]

def values(P,Q,T):
    for w in product((0,1),repeat=len(T)):
        V=set(j for a,B in zip(w,T) if a for j in B)
        yield tuple(b if k in V else a for k,(a,b) in enumerate(zip(P,Q)))

def menu_table():
    P=(3,48,12,48,48)
    Q=(48,3,48,48,12)
    S=Counter();two=Counter()
    for W in sorted({tuple(r[b] for b in Q) for r in profiles()}):
        I=tuple(i for i,(a,b) in enumerate(zip(P,W)) if a!=b)
        good=[]
        for R in partitions(I):
            if any(reduce(int.__xor__,(P[i]^W[i] for i in B),0) for B in R):continue
            if all(typ(v) in XI for v in values(P,W,R)):good.append(R)
        M=max(map(len,good))
        S[len(I),M]+=1
        if M==2:
            R,=tuple(Q for Q in good if len(Q)==M)
            two[R]+=1
    assert S=={(3,1):4,(4,1):22,(5,1):48,(5,2):16}
    assert two=={((1,2,3),(0,4)):4,((0,1,3),(2,4)):4,
                 ((1,2),(0,3,4)):4,((0,1),(2,3,4)):4}

def gp(n):
    return tuple(sorted({e(i,(i+1)%n) for i in range(n)}|{e(i,i+n) for i in range(n)}|{e(i+n,(i+2)%n+n) for i in range(n)}))
def rows(E,Z):return tuple(tuple(e for i,e in enumerate(E) if m>>i&1) for m in Z)
def verify(E,F):
    V={v for e in E for v in e}
    assert len(F)==6 and Counter(e for Q in F for e in Q)==dict.fromkeys(E,2)
    assert all(2*len(Q)==len(V) and {u for e in Q for u in e}==V for Q in F)

def pair_outcomes(B,Z,U):
    P=tuple(Z[i] for i in B['P'])
    all_types=set()
    for perm in profiles():
        W=tuple(perm[v] for v in U)
        O=tuple(W[i] for i in B['P'])
        F=A['transfer'](B,Z,W)
        groups={}
        for j,i in enumerate(B['P']):
            if P[j]!=O[j]:groups.setdefault(F[i],[]).append(j)
        V=tuple(groups.values())
        for Q in values(P,O,V):
            assert all(sum(v>>a&1 for v in Q)%2 for a in range(6))
            all_types.add(typ(Q))
    return all_types

def fixture():
    E=gp(13);H=(0,1,2,15,13);B=A['geometry'](E,H)
    assert not tuple(C['cyclic_cubic_cuts'](26,E,hi=4))
    assert not tuple(C['cyclic_cubic_cuts'](26,E,nonpentagonal=True))
    assert tuple(C['cyclic_cubic_cuts'](26,E,lo=5))
    raw=((313818624130,206697616642,13209182752,157315959840,329781905552,78554120976),
         (438095613200,3780461090,25825414416,209918837282,313944453248,107812630656),
         (13444064002,328708164656,559240450,109691675184,439437789312,207536476288),
         (109572556944,6498355344,164832092928,216367940352,326822409250,275284055074))
    assert all(len(set(R))==6 for R in raw)
    Z=tuple(A['encode'](B,rows(E,R)) for R in raw)
    titles=tuple(typ(tuple(W[i] for i in B['P'])) for W in Z)
    assert titles==(((1,3),(1,3)),((2,5),(2,5)),((1,4),(1,4)),((2,4),(2,4)))
    cmds=tuple(pair_outcomes(B,u,v) for u,v in combinations(Z,2))
    assert len(cmds)==6 and all(T<=XI for T in cmds)
    assert tuple(map(len,cmds))==(4,2,2,4,2,2)
    D=A['prep'](B,Z[:3])
    assert len(D['core'])==17 and max(map(len,D['D']))==3
    P=(5,10,10,10,48)
    W=A['solve'](D,P);assert W is not None
    assert tuple(W[i] for i in B['P'])==P and typ(P)==((1,5),(1,5))
    assert all(w in d for w,d in zip(W,D['D']))
    assert A['cap'](P)==(48,5,48,5,10)
    F=A['matchings'](B,W,A['cap'](P));verify(E,F)


def graph30():
    # Public House of Graphs row already identified in #944; no older proof
    # script is loaded. Pair/triple local-list question here is wholly new.
    s=b"]?@G?SGOGC?B_GO__@@A@_???C@????@?O?A??@H?????@HD?????A?_??`???E@c???????PG"
    V=[k-63 for k in s];n=V[0]
    bits=(v>>j&1 for v in V[1:] for j in range(5,-1,-1))
    return tuple(sorted(e for e,k in zip(((a,b) for b in range(n) for a in range(b)),bits) if k))

def ordinary(B):
    # Full small ordinary-3-colour search. Rename colours on the first
    # internal vertex without losing any possible colouring.
    D=[7]*len(B['L'])
    for i,c in zip(B['I'][0],(1,2,4)):D[i]=c
    def go(D):
        Q=[i for i,w in enumerate(D) if w.bit_count()==1]
        for i in Q:
            for j in B['J'][i]:
                b=D[j]&~D[i]
                if not b:return None
                if b!=D[j]:
                    D[j]=b
                    if b.bit_count()==1:Q.append(j)
        i=min((i for i,w in enumerate(D) if w.bit_count()>1),key=lambda j:D[j].bit_count(),default=-1)
        if i<0:return tuple(D)
        for b in (1,2,4):
            if b&D[i]:
                W=D.copy();W[i]=b;R=go(W)
                if R is not None:return R
        return None
    return go(D)

def snark():
    E=graph30();H=(6,7,15,14,10);B=A['geometry'](E,H)
    assert not tuple(C['cyclic_cubic_cuts'](30,E,hi=4))
    assert tuple(C['cyclic_cubic_cuts'](30,E,nonpentagonal=True))
    assert ordinary(B) is None
    raw=((11312979777810,5704289358996,18746462749281,907383161932,4557775087905,29139550610058),
         (9630694773844,3642770858636,20962134200993,13239243024674,4591395588370,18302202299465),
         (18746467983969,18353473471625,2496187601700,13881703450770,11312979777810,5577628460108),
         (5704288086177,9115028990241,29139545375370,4557836928268,20944418771538,907322594388))
    assert all(len(set(R))==6 for R in raw)
    Z=tuple(A['encode'](B,rows(E,R)) for R in raw)
    assert tuple(typ(tuple(W[i] for i in B['P'])) for W in Z)==(((1,3),(1,3)),((2,5),(2,5)),((1,4),(1,4)),((2,4),(2,4)))
    assert all(pair_outcomes(B,U,V)<=XI for U,V in combinations(Z,2))
    D=A['prep'](B,Z[:3]);assert len(D['core'])==31
    P=(33,10,12,12,20)
    W=A['solve'](D,P);assert W is not None
    assert typ(P)==((1,2),(1,5)) and A['cap'](P)==(20,33,18,33,10)
    F=A['matchings'](B,W,A['cap'](P));assert len(set(F))==6
    verify(E,F)

def main():
    menu_table();fixture();snark()
    print('PASS #957: all 90 leaf-to-leaf boundary alignments; 26-point and non-3-colourable 30-point triple local boxes escape all six pairs of original sources (720 relative labelings per pair), true caps.')
if __name__=='__main__':main()
