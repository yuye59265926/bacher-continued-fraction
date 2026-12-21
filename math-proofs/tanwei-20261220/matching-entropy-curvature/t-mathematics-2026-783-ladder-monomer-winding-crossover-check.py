"""Independent exact enumeration for A306 (standard library only)."""
from fractions import Fraction as F
from math import sqrt
from pathlib import Path
import runpy

if "winding_mode" not in globals():
    api=runpy.run_path(str(Path(__file__).with_name(
        "t-tool-2026-ladder-monomer-winding-crossover.py")))
    winding_mode=api["winding_mode"]; coefficient_t2=api["coefficient_t2"]
    ladder_edges=api["ladder_edges"]


def enumeration(L):
    E=ladder_edges(L); n=2*L
    adj=[[] for _ in range(n)]
    for i,(a,b) in enumerate(E):
        adj[a].append((b,i));adj[b].append((a,i))
    w=tuple((-1)**i for i in range(L))+tuple(-(-1)**i for i in range(L))+(0,)*L
    C=[[0]*(5+len(E)) for _ in range(n+1)]
    def rec(mask,B,q,monomers,zero_monomer):
        if not mask:
            v=C[monomers]
            v[0]+=1; v[1]+=q*q
            v[2]+=int(2*L in B);v[3]+=int(0 in B);v[4]+=zero_monomer
            for b in B:
                v[5+b]+=q
            return
        bit=mask&-mask
        i=bit.bit_length()-1
        rec(mask^bit,B,q,monomers+1,zero_monomer+int(i==0))
        for j,k in adj[i]:
            if mask>>j&1:
                rec(mask^bit^(1<<j),B+(k,),q+w[k],monomers,zero_monomer)
    rec((1<<n)-1,(),0,0,0)
    return C,w


def main():
    Zs=[]; case=0
    for L in (4,6,8,10):
        C,w=enumeration(L)
        for t in (F(0),F(1,10),F(1,4),F(1,2),F(1),F(2)):
            s=[sum(C[d][i]*t**d for d in range(2*L+1)) for i in range(len(C[0]))]
            Z,Q,pv,ph,pmon=s[:5]
            ans=winding_mode(L,t)
            assert ans["partition"]==Z and ans["winding_eigenvalue"]==Q/(2*L*Z)
            assert ans["vertical"]==pv/Z and ans["horizontal"]==ph/Z
            assert ans["monomer"]==pmon/Z
            assert (pv+2*ph+pmon)/Z==1
            assert all(v/Z==ans["winding_eigenvalue"]*ww for v,ww in zip(s[5:],w))
            case+=1
        Z0,A0=C[0][:2]; Z2,A2=C[2][:2]; Zs.append(Z0)
        assert coefficient_t2(L)==F(A2,2*L*Z0)-F(A0*Z2,2*L*Z0*Z0)
    assert Zs==[9,20,49,125]
    assert coefficient_t2(4)==F(-41,81)

    phi=(1+sqrt(5))/2
    scale=phi**7/(phi**2+1)
    for L in (64,96,128):
        assert abs(float(coefficient_t2(L))-scale)<1e-6
        B=L*phi**(-L)
        for theta in (0.1,1,10):
            t=F(str(sqrt(theta*B)))
            actual=float(winding_mode(L,t)["winding_eigenvalue"])/B
            assert abs(actual-(1+scale*theta))<1e-6
        t=F(1,L**2)
        assert abs(float(winding_mode(L,t)["winding_eigenvalue"]/t**2)-scale)<1e-4
    print(f"PASS: {case} exact all-matching enumerations/fugacities, full "
          "winding eigenvector, exact finite t^2 coefficient and 9 crossover "
          "probes plus 3 bulk-limit probes.")

if __name__=="__main__":
    main()
