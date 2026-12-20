"""A189: exact cone-jump angular ribbon density for the bodies in #666."""
from fractions import Fraction as Q

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))

def cone_parameters(u,v,rho,b,d,A,R,t,cosphi,sinphi,L,auxiliary="sphere"):
    u,v,rho,b,d,A,R,t,c,s,L=map(Q,(u,v,rho,b,d,A,R,t,cosphi,sinphi,L))
    if not (0<u<1 and v>0 and u*u+v*v==1 and c>0 and c*c+s*s==1):
        raise ValueError("invalid polar or azimuth data")
    if not (d>0 and 0<rho-d*u and A>0 and 0<R<1 and t>0 and L>0):
        raise ValueError("invalid radii, radial coordinate or centers")
    if abs(b)+rho>=1 or abs(b+d)+rho-d*u>=1:
        raise ValueError("both balls must be strictly inside the unit ball")
    if auxiliary not in {"sphere","meridian"}:
        raise ValueError("unknown auxiliary body")
    eff=v if auxiliary=="sphere" else v*c
    if L*L!=(A+t*u)**2+(t*eff)**2:
        raise ValueError("L is not the true radial norm for that auxiliary")
    w=(u,v*c,v*s)
    S0=(rho*u+b,rho*v*c,rho*v*s)
    dS=(d-d*u*u,-d*u*v*c,-d*u*v*s)
    G=(R*(A+t*u)/L,R*t*v*c/L,R*t*v*s/L if auxiliary=="sphere" else Q(0))
    K=d*R*A*A*v**4/L**3
    if auxiliary=="meridian":
        K*=c*c
    return {"n":w,"edge_base":S0,"edge_vector":dS,"aux_slope":G,"K":K,
            "rho":rho,"rho_change":-d*u,"frozen_radial":R*t/L if auxiliary=="sphere" else Q(0)}

def cone_seam_density(u,v,rho,b,d,A,R,t,cosphi,sinphi,L,kappa,auxiliary="sphere"):
    """At a true cone patch, dt dphi dy labels; all inputs rational."""
    k=Q(kappa)
    if not 0<=k<=1:
        raise ValueError("kappa not in [0,1]")
    data=cone_parameters(u,v,rho,b,d,A,R,t,cosphi,sinphi,L,auxiliary)
    S=data["edge_base"][:2]
    D=data["edge_vector"][:2]
    G=data["aux_slope"][:2]
    C0=1-k*k*dot(S,G)
    C1=-k*k*dot(D,G)
    r,h=data["rho"],data["rho_change"]
    self_moment=1-k*k*(dot(S,S)+dot(S,D)+dot(D,D)/3)
    angular_moment=r*C0+(r*C1+h*C0)/2+h*C1/3
    K=data["K"]
    frozen=K*data["frozen_radial"]*self_moment/10
    rotating=K*angular_moment/5
    turning=K*h*C1/60
    return {"frozen":frozen,"rotation":rotating,"actual":frozen+rotating,
            "midpoint":frozen+rotating-turning,"direction_turning":turning}

if __name__=="__main__":
    args=(Q(3,5),Q(4,5),Q(1,2),Q(-1,8),Q(1,4),1,Q(1,2),Q(7,15),1,0,Q(4,3),1)
    assert cone_seam_density(*args)["actual"]==Q(1468467,800000000)
    assert cone_seam_density(*args,auxiliary="meridian")["direction_turning"]==Q(81,25000000)
    assert cone_seam_density(*args,auxiliary="meridian")["frozen"]==0
    print("A189 exact four-way cone comparison: OK")
