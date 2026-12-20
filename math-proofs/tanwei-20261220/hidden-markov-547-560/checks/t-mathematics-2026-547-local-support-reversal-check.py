"""Author replay for #547. Put A70 at local_support_reversible.py (stdlib only)."""
from fractions import Fraction as Q
from itertools import product, combinations
from local_support_reversible import compile_local, positive_anchors, normalize_columns, demo


def rank(A):
    T=[list(map(Q,row)) for row in A]
    d=0
    for j in range(len(T[0])):
        k=next((k for k in range(d,len(T)) if T[k][j]),None)
        if k is None:
            continue
        T[k],T[d]=T[d],T[k]
        for i in range(d+1,len(T)):
            if T[i][j]:
                q=T[i][j]/T[d][j]
                for b in range(j,len(T[i])):
                    T[i][b]-=q*T[d][b]
        d+=1
        if d==len(T):
            break
    return d


def canonical(M,w):
    if not w:
        return Q(1)
    p,D=M['pairs'],M['triples']
    if len(w)==1:
        return sum(p[w[0]])
    out=p[w[0]][w[1]]
    for a,b,c in zip(w,w[1:],w[2:]):
        if not out:
            break
        out*=D[b][a][c]/p[a][b]
    return out


def replay(M,depth):
    P,pi,E=M['P'],M['pi'],M['emissions']
    d,m=len(P),len(E[0])
    assert len(pi)==d and m==len(M['pairs']) and sum(pi)==1
    assert all(sum(row)==1 and min(row)>=0 for row in P+E)
    assert all(pi[x]*P[x][y]==pi[y]*P[y][x] for x,y in product(range(d),repeat=2))
    targets=tuple(tuple((j,p) for j,p in enumerate(row) if p) for row in P)
    def walk(w,mu):
        nxt=[Q(0)]*d
        already=sum(mu)
        assert already==canonical(M,w) and already==canonical(M,w[::-1])
        if len(w)==depth:
            return 1
        for x,v in enumerate(mu):
            if v:
                for y,p in targets[x]:
                    nxt[y]+=v*p
        return 1+sum(walk(w+(a,),tuple(v*e[a] for v,e in zip(nxt,E))) for a in range(m))
    return sum(walk((a,),tuple(u*e[a] for u,e in zip(pi,E))) for a in range(m))


def units(m,j):
    return tuple(Q(i==j) for i in range(m))


def factors(sets):
    m=len(sets)
    raw=[]
    for S in sets:
        u=tuple(Q(1,2) if j in S else Q(1) for j in range(m))
        raw.append([(1/sum(u),u)]+[(Q(1,2),units(m,j)) for j in sorted(S)])
    return raw


def sample(m,tournament):
    arc={(i,(i+1)%m) for i in range(m)}
    if tournament:
        for i,j in combinations(range(m),2):
            if (j,i) not in arc:
                arc.add((i,j))
    return arc


def orientation(m,arc,depth):
    assert all((b,a) not in arc and a!=b for a,b in arc)
    assert all(any(b==i for a,b in arc) for i in range(m))
    sets=[{i}|{b for a,b in arc if a==i} for i in range(m)]
    raw=factors(sets)
    S=compile_local([normalize_columns(x) for x in raw])
    D=compile_local([normalize_columns(positive_anchors(x)) for x in raw],
                    expected=S['triples'])
    assert S['grouped_states']==3*m
    assert D['grouped_states']==2*m+len(arc)
    assert all(p==Q(1,m*m) for row in S['pairs'] for p in row)
    assert all(x>0 for A in S['triples'] for row in A for x in row)
    assert sum(map(rank,S['triples']))==2*m+len(arc)
    assert rank(S['P'])==3*m
    assert any(x==0 for row in S['P'] for x in row)
    assert all(x>0 for row in D['P'] for x in row)
    assert all(row.count(1)==1 for row in D['emissions'])
    for a,b in combinations(range(m),2):
        assert S['triples'][a][a] != S['triples'][a][b]
    words=tuple(product(range(m),repeat=2))
    H4=[[canonical(S,u+v) for v in words] for u in words]
    assert rank(H4)==3*m
    return replay(S,depth)+replay(D,depth)


def support_controls():
    # Equal point ray in slices 0 and 1, yet their rows at receiving label 2 disagree.
    S=compile_local([normalize_columns(x) for x in factors([{0,2},{1,2},{0,2}])])
    assert S['triples'][2][0] != S['triples'][2][1]
    assert all(len(G)==1 for G in S['groups'])
    # Shared ray with two positive entries: usual diffuse baseline and mixed reset.
    mixed=(Q(0),Q(0),Q(1,2),Q(1,2))
    raw=[]
    for a in range(4):
        if a<2:
            u=tuple(Q(1,2) if j==a or j>=2 else Q(1) for j in range(4))
            raw.append([(1/sum(u),u),(Q(1,2),units(4,a)),(Q(1),mixed)])
        else:
            u=tuple(Q(1,2) if j==a else Q(1) for j in range(4))
            raw.append([(1/sum(u),u),(Q(1,2),units(4,a))])
    M=compile_local([normalize_columns(x) for x in raw])
    assert M['grouped_states']==9 and M['source_factors']==10
    assert M['triples'][0][0]!=M['triples'][0][1]
    assert M['triples'][2][0]==M['triples'][2][1]
    assert M['triples'][3][0]==M['triples'][3][1]
    # Legitimate zero pairs: labels 0,1 are an iid class separate from label 2.
    r=(Q(1,2),Q(1,2),Q(0))
    Z=compile_local([[(1,r)],[(1,r)],[(1,units(3,2))]])
    assert Z['pairs'][0][2]==0 and Z['grouped_states']==2
    # Pair-marginal violation is rejected even if each slice itself is CP.
    try:
        compile_local([[(1,units(2,1))],[(1,units(2,1))]])
    except ValueError as e:
        assert str(e)=="asymmetric pair masses"
    else:
        raise AssertionError("inconsistent pair marginals passed")
    return replay(S,4)+replay(M,4)+replay(Z,4)


def main():
    M=compile_local(demo())
    assert M['grouped_states']==12 and M['source_factors']==14
    counts=[orientation(m,sample(m,t),d) for m,t,d in
            [(3,True,6),(4,True,5),(5,True,4),(6,False,4),(7,True,3)]]
    control=support_controls()
    print("PASS 5 orientations; exact pair-Hankel ranks:",[9,12,15,18,21])
    print("exact sparse/dense nonempty word counts:",counts)
    print("support controls:",control)


if __name__=='__main__':
    main()
