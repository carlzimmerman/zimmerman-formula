"""The field equations again, with three choices for gravity's own part.  kappa = 16 pi G = 4, c = k = 1.
 var = "lam"    : N sqrt(h) [R3 + K_ij K^ij - (1+lam) K^2]/kappa                       (as in fieldeq.py)
 var = "helper" : N sqrt(h) [R3 + k_ij k^ij - k^2]/kappa ,  k_ij = K_ij - h_ij D_m L^m / N ,  L^m varied
 var = "mult"   : N sqrt(h) [R3 + K_ij K^ij - K^2]/kappa + N sqrt(h) Z^m D_m K         , Z^m varied
One text of equations, used with three number types: ripple (value + first-order part), arrays on a grid (check at
full size against the action), and formulas (even universe).  ops: dt, dx(q,m), sqrt, const.
"""
from fractions import Fraction as F
import fieldeq as fe
from fieldeq import Exact, MP, Q, det, at, charpoly, hermitian
R3=range(3)
def equations(op,var,form,lam,f,pushes,dusts):
    """f: dict of fields (N,B0..,h00..,L0../Z0..).  pushes: list of dict(dY,Y,nu,rs, P(lower, form A) or p(density, form B), W(P)->(W,W')).
    dusts: list of dict(rs, v[3], adv, hold(slope), push index).  Returns E: dS/d(field)."""
    dt,dx,sq=op["dt"],op["dx"],op["sqrt"]; Z0=op["const"](0)
    S=lambda g: sum(g,Z0)
    N=f["N"]; Bs=[f[f"B{m}"] for m in R3]; h=[[f[f"h{min(i,j)}{max(i,j)}"] for j in R3] for i in R3]
    c2=lambda i,j:(h[(i+1)%3][(j+1)%3]*h[(i+2)%3][(j+2)%3]-h[(i+1)%3][(j+2)%3]*h[(i+2)%3][(j+1)%3])
    dtm=S(h[0][j]*c2(0,j) for j in R3); H=[[c2(j,i)/dtm for j in R3] for i in R3]; rh=sq(dtm)
    half=F(1,2) if op.get("exact",True) else .5
    dh=[[[dx(h[i][j],m) for m in R3] for j in R3] for i in R3]
    Gm=[[[S(half*H[i][l]*(dh[l][k][j]+dh[l][j][k]-dh[j][k][l]) for l in R3) for k in R3] for j in R3] for i in R3]
    Ric=[[S(dx(Gm[k][i][j],k)-dx(Gm[k][i][k],j) for k in R3)+S(Gm[k][k][l]*Gm[l][i][j]-Gm[k][j][l]*Gm[l][i][k] for k in R3 for l in R3) for j in R3] for i in R3]
    up=lambda T:[[S(H[i][k]*H[j][l]*T[k][l] for k in R3 for l in R3) for j in R3] for i in R3]
    tr=lambda T:S(H[i][j]*T[i][j] for i in R3 for j in R3)
    Ru,Rs=up(Ric),tr(Ric); dN=[dx(N,m) for m in R3]
    DDN=[[dx(dN[i],j)-S(Gm[k][i][j]*dN[k] for k in R3) for j in R3] for i in R3]; DDNu,Lap=up(DDN),tr(DDN)
    dB=[[dx(Bs[k],i) for i in R3] for k in R3]; kap=4
    K=[[(dt(h[i][j])-S(Bs[k]*dh[i][j][k]+h[k][j]*dB[k][i]+h[i][k]*dB[k][j] for k in R3))/(2*N) for j in R3] for i in R3]
    L1=1+lam if var=="lam" else 1
    if var=="helper":
        Lm=[f[f"L{m}"] for m in R3]; ell=S(dx(rh*Lm[m],m) for m in R3)/rh; K=[[K[i][j]-h[i][j]*ell/N for j in R3] for i in R3]     # from here on K is k
    Ku,k=up(K),tr(K); KK=S(K[i][j]*Ku[i][j] for i in R3 for j in R3)
    Pg=[[rh*(Ku[i][j]-L1*H[i][j]*k)/kap for j in R3] for i in R3]
    KKm=[[S(Ku[i][a]*h[a][b]*Ku[b][j] for a in R3 for b in R3) for j in R3] for i in R3]
    E={"N":rh/kap*(Rs-KK+L1*k*k)}; Pi=Pg; ext=[[Z0]*3 for _ in R3]
    if var=="helper":
        Pt=S(h[i][j]*Pg[i][j] for i in R3 for j in R3)
        for m in R3: E[f"L{m}"]=2*rh*dx(Pt/rh,m)
        g=S(dx(Pt*Lm[m],m) for m in R3); ext=[[H[i][j]*g-2*ell*Pg[i][j] for j in R3] for i in R3]
    if var=="mult":
        Zm=[f[f"Z{m}"] for m in R3]; q=S(dx(N*rh*Zm[m],m) for m in R3); zk=S(Zm[m]*dx(k,m) for m in R3)
        for m in R3: E[f"Z{m}"]=N*rh*dx(k,m)
        E["N"]=E["N"]+rh*zk+k*q/N; Pi=[[Pg[i][j]-q*H[i][j]/(2*N) for j in R3] for i in R3]
        ext=[[half*H[i][j]*N*rh*zk+q*Ku[i][j] for j in R3] for i in R3]
    for a in R3: E[f"B{a}"]=S(-1*Pi[i][j]*dh[i][j][a] for i in R3 for j in R3)+2*S(dx(S(Pi[i][j]*h[j][a] for j in R3),i) for i in R3)
    Eh=[[-1*dt(Pi[i][j])+S(dx(Bs[a]*Pi[i][j],a)-Pi[a][j]*dB[i][a]-Pi[i][a]*dB[j][a] for a in R3)
         -N*rh/kap*(Ru[i][j]-half*H[i][j]*Rs)+rh/kap*(DDNu[i][j]-H[i][j]*Lap)
         +N*rh/kap*(half*H[i][j]*(KK-L1*k*k)-2*(KKm[i][j]-L1*k*Ku[i][j]))+ext[i][j] for j in R3] for i in R3]
    for n,u in enumerate(pushes):
        dY,Y,nu,rs=u["dY"],u["Y"],u["nu"],u["rs"]
        if form=="A":
            Pl=u["P"]; Pu=[S(H[m][a]*Pl[a] for a in R3) for m in R3]; Pm=sq(S(Pl[m]*Pu[m] for m in R3)); W,W1=u["W"](Pm)
            dYu=[S(H[m][a]*dY[a] for a in R3) for m in R3]; PdY=S(Pl[m]*dYu[m] for m in R3)
            E[f"Y{n}"]=-1*S(dx(rh*Pu[m],m) for m in R3)+rh*nu-rs
            E[f"X{n}"]=-1*S(dx(rh*dYu[m]-N*rh*W1*Pu[m]/Pm,m) for m in R3)
            T=[[rh*(half*H[a][b]*PdY-half*(Pu[a]*dYu[b]+Pu[b]*dYu[a]))-N*rh*(half*H[a][b]*W-W1*Pu[a]*Pu[b]/(2*Pm)) for b in R3] for a in R3]
        else:
            p=u["p"]; pl=[S(h[m][a]*p[a] for a in R3) for m in R3]; pm=sq(S(pl[m]*p[m] for m in R3)); Pm=pm/rh; W,W1=u["W"](Pm)
            E[f"Y{n}"]=-1*S(dx(p[m],m) for m in R3)+rh*nu-rs
            for m in R3: E[f"P{n}{m}"]=dY[m]-N*W1*pl[m]/pm
            T=[[-1*N*rh*(half*H[a][b]*(W-W1*Pm)+W1*p[a]*p[b]/(2*Pm*rh*rh)) for b in R3] for a in R3]
        E["N"]=E["N"]-rh*W
        Eh=[[Eh[a][b]+T[a][b]+half*rh*nu*Y*H[a][b] for b in R3] for a in R3]
    for n,u in enumerate(dusts):
        rs,v=u["rs"],u["v"]; w=[v[m]+Bs[m] for m in R3]; wl=[S(h[m][a]*w[a] for a in R3) for m in R3]
        g=sq(N*N-S(wl[m]*w[m] for m in R3)); ul=[wl[m]/g for m in R3]
        E["N"]=E["N"]-rs*N/g
        for a in R3: E[f"B{a}"]=E[f"B{a}"]+rs*ul[a]
        Eh=[[Eh[i][j]+rs*w[i]*w[j]/(2*g) for j in R3] for i in R3]
        if "adv" in u:
            for i in R3:
                fo=-1*(N*dN[i]-half*S(dh[a][b][i]*w[a]*w[b] for a in R3 for b in R3)-S(wl[a]*dB[a][i] for a in R3))/g
                if u.get("dYfree"): fo=fo-u["dYfree"][i]
                E[f"x{n}{i}"]=u["rho"]*(fo-u["adv"](ul[i]))
    for i in R3:
        for j in range(i,3): E[f"h{i}{j}"]=Eh[i][j] if i==j else Eh[i][j]+Eh[j][i]
    return E

def ripple(B,var,form,lam,kinds,ords,gauge="h"):
    """background + ripple; returns names, matrix as in fieldeq.build"""
    Q.B=B; one=B.num(1); drop=["h02","h12","h22"]
    # only the divergence of L (and, on this background, only Z along the ripple) enters: the other two parts appear nowhere
    helper={"lam":[],"helper":["L2"],"mult":["Z2"]}[var]
    names=["N","B0","B1","B2","h00","h01","h11"]+helper
    fl=lambda nm,bg=0:Q(bg,{(nm,0):one})
    f={nm:fl(nm,1 if nm in("N","h00","h11") else 0) for nm in names}; f.update(h02=Q(0),h12=Q(0),h22=Q(1))
    if gauge=="iso": f["h22"]=F(1,2)*(f["h00"]+f["h11"])
    for m in (0,1): f[f"L{m}"]=Q(0); f[f"Z{m}"]=Q(0)
    P,Du=[],[]
    alld=[(q,i) for i,q in enumerate(kinds)]+[(q,None) for q in ords]
    for n,(q,i) in enumerate(alld):
        v0=q.get("v",(0,0,0)); xi=[fl(f"x{n}{m}") for m in R3]
        adv=lambda t,v0=v0: fe.dt(t)+sum((v0[m]*fe.dx(t,m) for m in R3),Q(0))
        d=dict(rho=q["rho"],v=[Q(v0[m])+adv(xi[m]) for m in R3],rs=Q(q["rho"])*(1-fe.dx(xi[2],2)),adv=adv)
        if i is not None:
            Y=fl(f"Y{i}"); s=[q["W1"]*q["n"][m] for m in R3]; dYf=[fe.dx(Y,m) for m in R3]; d["dYfree"]=dYf
            u=dict(Y=Y,dY=[Q(s[m])+dYf[m] for m in R3],nu=q["rho"],rs=d["rs"],W=lambda Pm,q=q:(fe.func(Pm,q["W0"],q["W1"]),fe.func(Pm,q["W1"],q["W2"])))
            names.append(f"Y{i}")
            if form=="A": X=fl(f"X{i}"); names.append(f"X{i}"); u["P"]=[Q(q["P0"]*q["n"][m])+fe.dx(X,m) for m in R3]
            else: u["p"]=[fl(f"P{i}{m}",q["P0"]*q["n"][m]) for m in R3]; names+=[f"P{i}{m}" for m in R3]
            P.append(u)
        names+=[f"x{n}{m}" for m in R3]; Du.append(d)
    E=equations(dict(dt=fe.dt,dx=fe.dx,sqrt=fe.sqrt,const=Q),var,form,lam,f,P,Du)
    if gauge=="iso":
        for r in ("h00","h11"): E[r]=E[r]+F(1,2)*E["h22"]
    ph={0:B.num(1),1:-1*B.I,2:B.num(-1)}; ix={n:c for c,n in enumerate(names)}; M=[]
    for r in names:
        row=[{} for _ in names]
        for (nm,nt),v in E[r].l.items():
            if not B.zero(v): row[ix[nm]][nt]=v*ph[nt]
        M.append(row)
    return names,M
