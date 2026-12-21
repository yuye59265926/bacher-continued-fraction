"""A459: real five-pole Kempe trajectory and two-ended star certifier.

The five external leaves n,...,n+4 are listed in cap-DIAGONAL order; the
cap edges are i--i+2. No edge ordering beyond consistent indices needed.
Operations use exact graph matchings, not abstract boundary possibilities.
"""
def incidence(n,E):
    I=[[] for _ in range(n+5)]
    for j,(u,v) in enumerate(E):
        if not (0<=min(u,v)<n and max(u,v)<n+5 and u!=v):
            raise ValueError("invalid edge in a cubic five-pole")
        I[u].append(j);I[v].append(j)
    if list(map(len,I))!=[3]*n+[1]*5:raise ValueError("degrees not 3 and 1")
    return I

def mask(c,k):
    return sum(1<<j for j,u in enumerate(c) if u==k)

def seed(n,E,c,i,I=None):
    I=incidence(n,E) if I is None else I
    if len(c)!=len(E) or any({c[j] for j in A}!={0,1,2} for A in I[:n]):
        raise ValueError("improper ordinary colouring")
    ports=tuple(c[I[n+j][0]] for j in range(5))
    if ports!=tuple(1 if j==i%5 else 2 if j==(i+1)%5 else 0 for j in range(5)):
        raise ValueError("incorrect port signature")
    return I

def _components(n,E,c,k,I):
    U={j for j,g in enumerate(c) if g in (0,k)}
    out=[]
    for j in sorted(U):
        if j not in U:continue
        C=[j];U.remove(j);V=set()
        for e in C:
            for v in E[e]:
                V.add(v)
                for h in I[v]:
                    if h in U:U.remove(h);C.append(h)
        out.append((tuple(sorted(v-n for v in V if v>=n)),tuple(sorted(C))))
    return tuple(out)

def turn(n,E,c,i,*,back=False,saturate=False,I=None):
    """True required Kempe path; optionally also switch all closed circuits."""
    I=seed(n,E,c,i,I); i%=5
    k=2 if back else 1
    a,b=((i+1)%5,(i-1)%5) if back else (i,(i+2)%5)
    C=_components(n,E,c,k,I)
    pairs={P:F for P,F in C if P}
    target=tuple(sorted((a,b)))
    guard=tuple(sorted(((i+2)%5,(i+3)%5) if back else ((i+3)%5,(i+4)%5)))
    if set(pairs)!={target,guard}:raise ValueError("unexpected real Kempe endpoints")
    loops=tuple(R for p,R in C if not p)
    move=set(pairs[target]); main=tuple(sorted(move))
    if saturate:
        for R in loops:move.update(R)
    rho=(0,2,1)
    d=tuple(rho[k-x if j in move else x] for j,x in enumerate(c))
    seed(n,E,d,(i-1 if back else i+1),I)
    vertices=lambda J:frozenset(v for j in J for v in E[j] if v<n)
    return {"seed":d,"main":main,"loops":loops,"companion":pairs[guard],
            "visited":vertices(move),"companion_vertices":vertices(pairs[guard])}

def _vcheck(I,rows):
    return all(sum(r>>j&1 for j in A)==1 for r in rows for A in I)

def _star(n,E,rows,i,I):
    if not _vcheck(I[:n],rows):raise ValueError("not real matching rows")
    for k,r in enumerate(rows):
        if tuple((r>>I[n+j][0])&1 for j in range(5))!=tuple(j==(i+k)%5 for j in range(5)):
            raise ValueError("not the specified singleton rows")
    ans=[]
    for j in range(len(E)):
        q=sum(1<<k for k,r in enumerate(rows) if (r>>j)&1)
        if q.bit_count() not in (1,2):return None
        ans.append(q|(32 if q.bit_count()==1 else 0))
    return tuple(ans)

def _hit(n,E,r):
    return frozenset(v for j,e in enumerate(E) if (r>>j)&1 for v in e if v<n)

def rolling(n,E,colours,i=0):
    """Five consecutive real seeds give two neighbouring four-state windows."""
    if len(colours)!=5:raise ValueError("give five seeds")
    I=incidence(n,E)
    for j,c in enumerate(colours):seed(n,E,c,i+j,I)
    for a,b in zip(colours,colours[1:]):
        if mask(a,2)!=mask(b,1):raise ValueError("the physical singleton was not retained")
    M=tuple(mask(c,0) for c in colours)
    N=tuple(mask(c,1) for c in colours)+(mask(colours[-1],2),)
    U=(1<<len(E))-1
    D=(N[0]&N[2]&N[4],N[1]&N[3]&N[5])
    omitted=U^(M[0]|M[1]|M[2]|M[3]|M[4])
    assert not D[0]&D[1] and (D[0]|D[1])==omitted
    parity=U^M[0]^M[1]^M[2]^M[3]^M[4]
    assert parity==N[0]^N[5]
    hits=tuple(_hit(n,E,a^b) for a,b in zip(M,M[1:]))
    for j,v in enumerate(D):assert _hit(n,E,v)==set(range(n))-hits[j]-hits[j+2]
    stars=tuple(None if v else _star(n,E,N[j:j+5],i+j,I) for j,v in enumerate(D))
    return {"majors":M,"singletons":N,"defects":D,"omitted":omitted,
            "return_difference":parity,"visits":hits,"labels":stars}

def outer_complete(n,E,left,right,i=0,*,saturate_left=True,saturate_right=True):
    """Solve both outer closure choices once the middle seed pair is given.

    left/right have phases i+1,i+2 with the same physical singleton at
    i+2. With both saturations (default), no solution iff intersection of
    the two compulsory unused companions is nonempty.
    Flags are for controlled comparisons only; if not both True, a negative
    result only describes the selected two activities.
    """
    I=seed(n,E,left,i+1);seed(n,E,right,i+2,I)
    if mask(left,2)!=mask(right,1):raise ValueError("middle transition not coherent")
    a=turn(n,E,left,i+1,back=True,saturate=saturate_left,I=I)
    b=turn(n,E,right,i+2,saturate=saturate_right,I=I)
    N=tuple(mask(c,1) for c in (a["seed"],left,right,b["seed"]))+(mask(b["seed"],2),)
    D=N[0]&N[2]&N[4]
    S=set(range(n))-a["visited"]-b["visited"]
    assert S==_hit(n,E,D)
    if saturate_left and saturate_right:
        assert S==a["companion_vertices"]&b["companion_vertices"]
    labels=None if D else _star(n,E,N,i,I)
    return {"defect":D,"uncovered":frozenset(S),"left":a,"right":b,
            "labels":labels,"singletons":N}

def fixed_four(n,E,M,i=0):
    """Recover all true paths with four given consecutive 3-port major rows.

    Chosen canonical singletons plus disjoint even invisible cycle masks:
    XOR any subset of the returned cycles into ALL five rows to get exactly
    the other solutions. No enumeration of colourings; a failing row input
    or edge/vertex pattern is distinguished. Defect size is constant.
    """
    I=incidence(n,E);Q=(1<<len(E))-1
    if len(M)!=4 or any(x<0 or x&~Q for x in M) or not _vcheck(I[:n],M):
        raise ValueError("give four actual pole matching rows")
    for u,r in enumerate(M):
        if tuple((r>>I[n+j][0])&1 for j in range(5))!=tuple(j not in ((i+u)%5,(i+u+1)%5) for j in range(5)):
            raise ValueError("major rows have incorrect ports")
    N=[0]*5; univ=set()
    for j,e in enumerate(E):
        m=[r>>j&1 for r in M]
        if 1 not in m:univ.add(j);continue
        x=[0]*5;a=m.index(1)
        for k in range(a-1,-1,-1):x[k]=1-m[k]-x[k+1]
        for k in range(a+1,4):x[k+1]=1-m[k]-x[k]
        if any(z not in (0,1) for z in x):return {"failure":("edge-word",j,tuple(m))}
        for k,z in enumerate(x):
            if z:N[k]|=1<<j
    G={j:[] for j in univ}; pin={}
    for v,L in enumerate(I[:n]):
        s=[j for j in L if j in univ];d=1-sum(N[0]>>j&1 for j in L)
        if len(s)==0:
            if d:return {"failure":("degree",v)}
        elif len(s)==1:
            if d not in (0,1):return {"failure":("degree",v)}
            pin.setdefault(s[0],[]).append((d,v))
        else:
            assert len(s)==2 and d==1
            a,b=s;G[a].append(b);G[b].append(a)
    ori={};free=[]
    for a in sorted(G):
        if a in ori:continue
        ori[a]=0;todo=[a];need=None
        for b in todo:
            for d,v in pin.get(b,[]):
                x=d^ori[b]
                if need is not None and x!=need:return {"failure":("pins",tuple(todo),v)}
                need=x
            for h in G[b]:
                if h not in ori:ori[h]=1^ori[b];todo.append(h)
                elif ori[h]==ori[b]:return {"failure":("odd-invisible-cycle",tuple(todo))}
        if need is None:
            assert all(len(G[j])==2 for j in todo)
            free.append(sum(1<<j for j in todo))
        elif need:
            for b in todo:ori[b]^=1
    for j,g in ori.items():
        for k in range(5):
            if g^(k&1):N[k]|=1<<j
    assert _vcheck(I[:n],N)
    assert all(((a|b|m)==Q and not (a&b or a&m or b&m)) for a,b,m in zip(N,N[1:],M))
    D=N[0]&N[2]&N[4]
    assert _hit(n,E,D)==set(range(n))-_hit(n,E,M[0]^M[1])-_hit(n,E,M[2]^M[3])
    return {"singletons":tuple(N),"cycles":tuple(free),"defect":D,
            "labels":None if D else _star(n,E,N,i,I)}

def central_cnf(n,E,left,i=0):
    """Exact CNF for existence of a completing coherent middle transition.

    left is the seed at phase i+1 of a genuine non-3-colourable capped pole.
    Vars 1..k are all central closed cycles, remaining vars represent
    vertices after contracting the preserved physical singleton. The
    separation clauses leave the two prescribed companion endpoints on
    the yes side, pin the left companion to no, and forbid crossing M'
    edges. Does not call a SAT solver or make a SAT-complexity claim.
    """
    I=seed(n,E,left,i+1)
    L=turn(n,E,left,i+1,back=True,I=I)
    T=turn(n,E,left,i+1,I=I)
    S=mask(left,2); k=len(T["loops"]); nvars=k
    q=[0]*(n+5); central={}
    for j,(u,v) in enumerate(E):
        if S>>j&1:
            nvars+=1;q[u]=q[v]=nvars
    for v in range(n+5):
        if not q[v]:nvars+=1;q[v]=nvars
    for h,A in enumerate(T["loops"],1):central.update((j,h) for j in A)
    clauses=set()
    for v in (n+i%5,n+(i+1)%5):clauses.add((q[v],))
    for v in L["companion_vertices"]:clauses.add((-q[v],))
    for j,(u,v) in enumerate(E):
        if q[u]==q[v]:continue
        o=T["seed"][j]
        if j in central:
            h=central[j];g=(h if o==0 else -h,)
        elif o==0:g=()
        else:continue
        clauses.add(tuple(sorted(g+(-q[u],q[v]))))
        clauses.add(tuple(sorted(g+(q[u],-q[v]))))
    return {"variables":nvars,"cycles":T["loops"],"q":tuple(q),
            "clauses":tuple(sorted(clauses)),"plain_right":T["seed"]}

def realize_central(n,E,left,bits,i=0):
    """Read a 0/1 vector in variable order and check a genuine BF witness."""
    A=central_cnf(n,E,left,i);bits=tuple(bits)
    if len(bits)!=A["variables"] or any(x not in (0,1) for x in bits):
        raise ValueError("wrong Boolean assignment")
    if not all(any(bool(bits[abs(l)-1])==(l>0) for l in p) for p in A["clauses"]):
        raise ValueError("assignment fails the compiled clauses")
    right=list(A["plain_right"])
    for V,x in zip(A["cycles"],bits):
        if x:
            for j in V:right[j]=2-right[j]
    out=outer_complete(n,E,left,tuple(right),i)
    assert out["labels"] is not None
    return out
