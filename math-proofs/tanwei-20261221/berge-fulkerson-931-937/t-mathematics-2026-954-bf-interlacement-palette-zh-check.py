
"""#954 exact reproduction on true cubic graphs, including high-girth countercontrol."""
from runpy import run_path
from pathlib import Path
from itertools import combinations,product
from collections import Counter
def local(p):return run_path(str(Path(__file__).with_name(p)))
A=local('t-tool-2026-bf-interlacement-palette.py')
C=local('t-tool-2026-cubic-small-cycle-cuts.py')
NEG=((0,1),(0,11),(0,12),(1,2),(1,14),(2,3),(2,16),(3,4),(3,19),(4,5),(4,13),(5,6),(5,22),(6,7),(6,15),(7,8),(7,24),(8,9),(8,21),(9,10),(9,18),(10,11),(10,23),(11,25),(12,13),(12,15),(13,18),(14,15),(14,24),(16,17),(16,20),(17,18),(17,23),(19,20),(19,22),(20,21),(21,25),(22,23),(24,25),)
DM=((12,15),(13,18),(14,24),(16,20),(17,23),(19,22),(21,25),)
MCOL=[0,1,2,1,2,0,2,1,2,0,2,1,2,0,2,1,2,2,0,1,0,0,2,2,0,1,1,0,1,0,1,2,1,0,1,2,1,0,0]

def rings(n):
    return tuple(tuple(sorted((i,(i+1)%n))) for i in range(n))
def verify(E,F):
    V={u for e in E for u in e}
    assert len(F)==6
    assert all(len(R)*2==len(V) and {v for e in R for v in e}==V for R in F)
    assert Counter(e for R in F for e in R)==dict.fromkeys(E,2)
def color(E,Y):
    assert len(E)==len(Y)
    V={u for e in E for u in e}
    for u in V:assert {j for e,j in zip(E,Y) if u in e}=={0,1,2}

def positive_cactus():
    H=(10,6,9,11,8,13,1,12,4,2,0,3,7,5)
    E=tuple(sorted(set(rings(14))|{tuple(sorted((i,j))) for i,j in enumerate(H)}))
    P=((3,11),(4,5),(12,13),(0,10),(1,6),(2,9),(7,8))
    Q=((3,4),(5,13),(11,12),(0,10),(1,6),(2,9),(7,8))
    D=A['model'](E,P,Q);J,s=A['interlacement'](D)
    assert J==((0,1),(0,2)) and s==(1,1,0)
    w=A['cactus'](J,s);assert A['count_parity'](J,w)==s
    F=A['complete'](D,w);verify(E,(P,Q)+F)
    # Same simple Hamiltonian graph, different legitimate pair: an even path in an
    # isolated chord component makes extension of this pair impossible.
    P=((0,10),(1,2),(3,11),(8,9),(4,5),(12,13),(6,7))
    Q=((0,1),(2,3),(10,11),(8,9),(4,5),(12,13),(6,7))
    D=A['model'](E,P,Q);J,s=A['interlacement'](D)
    assert J==() and s==(1,1,0)
    assert A['cactus'](J,s) is None
    ham=rings(14);P0,Q0=ham[::2],ham[1::2];S0=tuple(e for e in E if e not in ham)
    verify(E,(P0,P0,Q0,Q0,S0,S0))

def petersen():
    Ep=tuple(tuple(sorted((i,(i+1)%5))) for i in range(5))+tuple((i,i+5) for i in range(5))+tuple(
        tuple(sorted((5+i,5+(i+2)%5))) for i in range(5))
    P=((0,5),(1,2),(3,4),(7,9),(6,8));Q=((0,1),(2,3),(4,9),(5,7),(6,8))
    D=A['model'](Ep,P,Q);H,q=A['interlacement'](D)
    assert H==tuple(combinations(range(4),2)) and q==(0,1,0,1)
    assert A['binary'](H,q) is None
    d=(1,2,1,3);assert A['count_parity'](H,d)==q
    F=A['complete'](D,d);verify(Ep,(P,Q)+F)

def non_cactus():
    E=NEG;P=rings(12)[::2]+DM;Q=rings(12)[1::2]+DM
    color(E,MCOL)
    s=tuple(tuple(e for e,k in zip(E,MCOL) if k==a) for a in range(3))
    verify(E,s+s)
    assert not tuple(C['cyclic_cubic_cuts'](26,E,lo=1,hi=5,nonpentagonal=True))
    D=A['model'](E,P,Q);H,q=A['interlacement'](D)
    assert len(D['C'])==1 and len(D['C'][0])==12 and not D['N']
    assert H==((0,1),(0,2),(0,3),(1,2),(1,3),(1,4),(2,4),(2,5),(3,4),(3,5),(4,5))
    assert q==(0,0,1,1,0,0)
    Q0={0}
    while (S:={u for a,b in H if {a,b}&Q0 for u in (a,b)})!=Q0:Q0=S
    assert len(Q0)==6 and sum(q)%2==0
    po={A['count_parity'](H,d) for d in product((1,2,3),repeat=6)}
    assert len(po)==31 and q not in po

def multi_circuit():
    E=rings(4)+tuple((a+4,b+4) for a,b in rings(4))+tuple((i,i+4) for i in range(4))
    Q=E[::2][:4]; P=tuple(e for e in E[:8] if e not in Q)
    D=A['model'](E,P,Q);assert len(D['C'])==2
    F=A['complete'](D,(1,)*4);verify(E,(P,Q)+F)

def main():
    positive_cactus();petersen();non_cactus();multi_circuit()
    print('PASS #954: true cubic cactus yes/no; Petersen requires 3 direction classes; high 26-point parity false positive.')
if __name__=='__main__':main()
