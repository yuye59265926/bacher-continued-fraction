#!/usr/bin/env python3
"""Width-two signed angular QP certificate + exact rank-two detection, #501.

JSON: parents is a fill-in construction (<=2 older neighbors, a clique);
edges is [u,v,sign,positive_length] rows; angles maps "u,v" to angles/pi
for every fill-in edge; multipliers maps named active inequalities to
nonnegative rationals. Returns exact optimum coefficient of pi^2 and
checks if it is attained by a planar phase using only physical-edge pins.
"""
import sys
import json
from fractions import Fraction as F


def rat(x):
    if type(x) not in (str,int,F):raise ValueError("exact rational required")
    return F(x)


def edge(u,v):return tuple(sorted((u,v)))


def key(e):return f"{e[0]},{e[1]}"


def layout(parents):
    if not parents:raise ValueError("nonempty parent construction required")
    E=set();T=[];P=[]
    for v,p in enumerate(parents):
        if len(p)>2 or any(type(u) is not int or not 0<=u<v for u in p) or len(set(p))!=len(p):
            raise ValueError("at most two distinct earlier parents")
        p=tuple(sorted(p));P.append(p)
        if len(p)==2:
            if p not in E:raise ValueError("parents must form an existing edge")
            T.append((p[0],p[1],v))
        E.update((u,v) for u in p)
    inequalities={}
    for e in sorted(E):
        inequalities["lo:"+key(e)]=({e:-1},0)
        inequalities["hi:"+key(e)]=({e:1},1)
    for u,v,w in T:
        es=(edge(u,v),edge(u,w),edge(v,w))
        tag=f"tri:{u},{v},{w}:"
        for e in es:inequalities[tag+key(e)]=({f:1 if e==f else -1 for f in es},0)
        inequalities[tag+"sum"]=({e:1 for e in es},2)
    return tuple(P),E,inequalities


def merge(I):
    S=[]
    for a,b in sorted(I):
        if S and a<=S[-1][1]:
            S[-1]=(S[-1][0],max(S[-1][1],b))
        else:S.append((a,b))
    return S


def compatible(U,V):
    I=[]
    for a,b in U:
        for c,d in V:
            x,y=a-d,b-c
            I.append((0 if x<=0<=y else min(abs(x),abs(y)),max(abs(x),abs(y))))
            x,y=a+c,b+d
            p,q=min(x,2-x),min(y,2-y)
            I.append((min(p,q),1 if x<=1<=y else max(p,q)))
    return merge(I)


def intersection(U,V):
    return merge([(max(a,c),min(b,d)) for a,b in U for c,d in V if max(a,c)<=min(b,d)])


def split(U,V,z):
    for a,b in U:
        for c,d in V:
            for q in (z,-z):
                x=max(a,c+q)
                if x<=min(b,d+q):return x,x-q
            for q in (z,2-z):
                x=max(a,q-d)
                if x<=min(b,q-c):return x,q-x
    raise ArithmeticError("internal interval reconstruct failed")


def distance(a,b):
    v=(a-b)%2
    return min(v,2-v)


def planar(parents,E,pins):
    D={e:[(pins[e],pins[e])] if e in pins else [(F(0),F(1))] for e in E}
    for w in reversed(range(len(parents))):
        p=parents[w]
        if len(p)==2:
            u,v=p
            D[p]=intersection(D[p],compatible(D[u,w],D[v,w]))
            if not D[p]:return None
    phases=[]
    for w,p in enumerate(parents):
        if not p:
            phases.append(F(0))
        elif len(p)==1:
            u=p[0];phases.append((phases[u]+D[u,w][0][0])%2)
        else:
            u,v=p;z=distance(phases[u],phases[v])
            x,y=split(D[u,w],D[v,w],z)
            phases.append(next(q%2 for q in (phases[u]+x,phases[u]-x) if distance(q,phases[v])==y))
    assert all(distance(phases[u],phases[v])==x for (u,v),x in pins.items())
    return phases


def verify(spec):
    parents,E,A=layout(spec["parents"])
    raw=spec["angles"]
    if set(raw)!={key(e) for e in E}:raise ValueError("angle certificate must cover all fill edges")
    x={e:rat(raw[key(e)]) for e in E}
    slacks={name:b-sum((x[e]*a for e,a in row.items()),F(0))
            for name,(row,b) in A.items()}
    if min(slacks.values(),default=F(0))<0:raise ValueError("infeasible angle assignment")
    grad={e:F(0) for e in E}
    obj=F(0);pins={}
    for u,v,s,r in spec["edges"]:
        if type(u) is not int or type(v) is not int or (e:=edge(u,v)) not in E:
            raise ValueError("physical edge outside certified completion")
        if type(s) is not int or s not in (-1,1) or rat(r)<=0:
            raise ValueError("bad signed length")
        d=x[e]-(1 if s<0 else 0);w=1/rat(r)
        obj+=w*d*d;grad[e]+=2*w*d;pins[e]=x[e]
    for name,y in spec["multipliers"].items():
        y=rat(y)
        if name not in A or y<0 or (y and slacks[name]):
            raise ValueError("bad multiplier or nonzero complementary slack")
        for e,v in A[name][0].items():grad[e]+=y*v
    if any(grad.values()):raise ValueError("stationarity does not hold exactly")
    p=planar(parents,E,pins)
    return {"angular_pi2_coefficient":str(obj),"rank_two_optimal":p is not None,
            "rank_two_phases_pi_units":[str(q) for q in p] if p is not None else None,
            "physical_edges_certified":len(pins)}


def triangle():
    return {"parents":[[],[0],[0,1]],"edges":[[0,1,-1,1],[0,2,-1,1],[1,2,-1,1]],
            "angles":{k:"2/3" for k in ("0,1","0,2","1,2")},
            "multipliers":{"tri:0,1,2:sum":"2/3"}}


def three_bundles():
    p=[[],[0],[0,1]];ang={};edges=[];l={}
    for u,v in ((0,1),(0,2),(1,2)):
        ang[key((u,v))]="1/2"
        for s in (1,-1):
            w=len(p);p.append([u,v])
            edges.extend(((u,w,1,"1/2"),(v,w,s,"1/2")))
            ang[key((u,w))]="1/4"
            ang[key((v,w))]="1/4" if s==1 else "3/4"
            l[f"tri:{u},{v},{w}:"+key((u,v) if s==1 else (v,w))]=1
    return {"parents":p,"edges":edges,"angles":ang,"multipliers":l}


def main():
    if sys.argv[1:]==["--example"]:
        print(json.dumps(three_bundles()))
    elif len(sys.argv)==1:
        print(json.dumps(verify(json.load(sys.stdin))))
    else:raise SystemExit("usage: spherical_width2_qp.py [--example]")


if __name__=="__main__":
    main()
