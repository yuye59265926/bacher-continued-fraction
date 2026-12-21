
"""#951 author check: one true closed exterior repair and a nontrivial locked domain."""
from pathlib import Path
from runpy import run_path
def local(p):return run_path(str(Path(__file__).with_name(p)))
T=local('t-tool-2026-bf-exterior-cycle-domain.py')
A=T['A']
Z=local('t-mathematics-2026-950-bf-cross-cover-twin-residual-zh-check.py')
L=Z['L']
F=(20,33,10,40,17,6,36,18,9,24,34,5,3,3,12,12,48,9,48,6,48,48,48,12,48,10,33,20,48,9,6,36,9,18,5,10,3,48,12,48,3,36,3,24,12,5,17,10,48,10,18,12,3,36,34,48,6,9,33,20,9,)
G=(12,17,34,3,24,36,36,10,17,3,36,24,48,24,36,3,5,24,3,36,3,10,48,12,48,5,10,48,9,6,48,40,5,18,10,5,20,40,34,17,12,33,20,10,34,10,24,6,5,36,17,3,48,5,5,48,48,10,9,18,40,)

def main():
    E,W=Z['graph'](2) # reuse literal high-girth graph D2 and independently read its tiny check
    protect=tuple(i for i,(u,v) in enumerate(E) if u<12)
    assert len(protect)==22 and all(F[i]==W[i] for i in protect)
    assert Z['view'](E,F)==((1,4),(1,4)) and Z['view'](E,G)==((2,4),(2,4))
    q=A['exact'](E,F,G,L,0,1)
    assert q['state']=='odd' and tuple(map(len,q['witness']))==(9,13)
    assert any(m==2 and not set(e)&set(L) for e,m in zip(E,q['A']))
    D=T['domain'](E,F,G,L,0,1,0,2,protect)
    assert D['state']=='forest_success' and D['forest'] and D['one_path'] and D['odd_counts']==(2,)
    (K,)=D['eligible']
    truth=(18,35,19,40,36,42)
    assert {E[j] for j in K}=={tuple(sorted((truth[i-1],truth[i]))) for i in range(6)}
    assert {E[p[0]] for p in D['contacts'].values()}=={(36,40),(18,42)}
    assert all(len(p)==1 for p in D['contacts'].values())
    assert all(D['labels'][i]==F[i] for i in protect+A['check'](E,F,L))
    assert set(i for i,(x,y) in enumerate(zip(F,D['labels'])) if x!=y)==set(K)
    assert Z['view'](E,D['labels'])==((1,4),(1,4))
    assert tuple(len(v) for v,p in D['resolved']['cycles'])==(24,)
    Z['full'](E,D['resolved']['labels'],(1,2))

    E,_=Z['graph'](1)
    protect=tuple(i for i,(u,v) in enumerate(E) if u<12)
    F0,G0=Z['LEFT_ODD'],Z['RIGHT']
    q=T['domain'](E,F0,G0,L,0,1,0,3,protect)
    assert q['state']=='locked' and q['forest'] and q['one_path']
    assert tuple(map(len,q['old_cycles']))==(9,13)
    assert q['odd_counts']==(1,1)
    (K,)=q['eligible'];assert len(K)==6 and len(q['contacts'])==1
    assert set(q['contacts'])=={(0,1)}
    ZZ=tuple(x^9 if j in K else x for j,x in enumerate(F0))
    assert all(ZZ[i]==F0[i] for i in protect)
    q1=A['exact'](E,ZZ,G0,L,0,1)
    assert q1['state']=='odd' and tuple(map(len,q1['witness']))==(9,9)
    # Same physical graph and G0 nevertheless admit a repair by a wider reselection.
    S=A['exact'](E,Z['LEFT_GOOD'],G0,L,0,1)
    assert S['state']=='good'
    Z['full'](E,S['labels'],(1,2))
    print('PASS #951: real W-fixed [14] 6-cycle joins 9+13 to 24; nontrivial locked fixed-palette control')
if __name__=='__main__':main()
