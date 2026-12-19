#!/usr/bin/env python3
"""Exact rational coefficients for long-subdivision spherical edge bounds.

Input JSON keys n, edges ([[u,v,parity_sign,length_ratio], ...]), optional
phases (angles in units pi), cycle_packing ([[edge_ids,weight], ...]).
Edges may be parallel, lengths positive rational, sign +1 even / -1 odd.
Output coefficients are for L times the SUM of squared W2 edge errors,
in units pi**2. No optimization over all phases or the elliptope is done.
"""
from fractions import Fraction as F
import json
import sys

def certificate(n,edges,phases=None,cycle_packing=()):
    if type(n) is not int or n<2: raise ValueError("need at least two base vertices")
    E=[]
    for a,b,s,r in edges:
        r=F(r)
        if type(a) is not int or type(b) is not int or not (0<=a<n and 0<=b<n) or a==b:
            raise ValueError("bad endpoints")
        if type(s) is not int or s not in (-1,1) or r<=0:
            raise ValueError("nonpositive length or invalid parity sign")
        E.append((a,b,s,r))
    if not E: raise ValueError("need an edge")
    out={}
    if phases is not None:
        if len(phases)!=n: raise ValueError("phase count does not match")
        p=list(map(F,phases))
        total=F(0)
        for a,b,s,r in E:
            x=(p[a]-p[b]+(s==-1))%2
            d=min(x,2-x)
            total+=d*d/r
        out["phase_upper_coefficient_pi2"]=total/16
    cap=[F(0)]*len(E)
    B=F(0)
    for ids,w in cycle_packing:
        w=F(w)
        if len(ids)<2 or len(set(ids))!=len(ids) or w<0:
            raise ValueError("cycle packing must use simple cycles and nonnegative weights")
        V={};L=F(0);sign=1
        for e in ids:
            if type(e) is not int or not 0<=e<len(E): raise ValueError("bad edge index")
            a,b,s,r=E[e]
            V.setdefault(a,[]).append(b);V.setdefault(b,[]).append(a)
            L+=r;sign*=s
            cap[e]+=w
            if cap[e]>1: raise ValueError("cycle packing exceeds edge capacity")
        if sign!=-1 or any(len(u)!=2 for u in V.values()):
            raise ValueError("each listed cycle must be closed and have odd total parity")
        seen=set();q=[next(iter(V))]
        while q:
            z=q.pop()
            if z not in seen: seen.add(z);q.extend(V[z])
        if len(seen)!=len(V): raise ValueError("cycle is disconnected")
        B+=w/L
    if cycle_packing: out["cycle_lower_coefficient_pi2"]=B/16
    if len({i for a,b,s,r in E for i in (a,b)})==2:
        A=sum((1/r for a,b,s,r in E if s==1),F(0))
        C=sum((1/r for a,b,s,r in E if s==-1),F(0))
        out["theta_exact_coefficient_pi2"]=A*C/(16*(A+C))
        out["theta_optimal_terminal_difference_pi"]=C/(A+C)
    return out

def main():
    inp=json.load(sys.stdin,parse_float=F)
    ans=certificate(**inp)
    print(json.dumps({k:str(x) for k,x in ans.items()},indent=2))
if __name__=="__main__":
    main()
