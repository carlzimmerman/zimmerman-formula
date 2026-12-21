"""SHO23 estimators: SHO15's routes A and B with the disc field T inside the prediction. Information only; kappa = 1/2 is FITTED."""
import os,sys
import numpy as np, sho23_field as F
c=F.c; LN10=c.LN10; SU=np.log(1.6); SV=np.log(1.5); UR=np.log(F.UN/.5)/SU; VR=np.log(F.AN/9e-11)/SV
PW=[(i,j) for i in range(4) for j in range(4-i)]
def basis(u,v): return np.array([u**i*v**j for i,j in PW])
def dbasis(u,v): return np.array([i*u**max(i-1,0)*v**j for i,j in PW])
_Q=np.array([basis(u,v) for u in UR for v in VR]); _PI=np.linalg.pinv(_Q)
def load():
    raw=F.rows(); out=[]
    for x in raw:
        if not c.good(x): continue
        z=np.load(os.path.join(F.TD,x["name"]+".npz")); T={k:z[k]*LN10 for k in ("T","Tq","Tu")}
        k=np.isfinite(T["T"]).all((0,1))&np.isfinite(T["Tq"]).all((0,1))&np.isfinite(T["Tu"]).all((0,1))
        for n in VARS: k&=np.isfinite(z[n]).all(0)
        x["keep"]=k&(np.abs(np.nan_to_num(z["T"][2,2],nan=9))<=.3)
        x["C"]={n:_PI@np.nan_to_num(T[n].reshape(25,-1)) for n in T}
        for n in VARS:
            d=np.nan_to_num(z[n]-z["base2"])*LN10; b=(d[1]-d[0])/2; e=(d[1]+d[0])/2; C=x["C"]["T"].copy(); C[PW.index((0,0))]+=e; C[PW.index((0,1))]+=b; x["C"][n]=C
        x["C"]["round"]=np.zeros_like(x["C"]["T"]); x["recon"]=z["recon"]; out.append(x)
    return out
VARS=("zs2","zs05","zg2","zg05","raw","t1","t025")
BASE=dict(H0=67.4,Yd=0.5,Yb=0.7,gas=1.0,stars=1.0,dist=1.0,incshift=0.0,sigma=0.0,law="simple",field="T",e_ext=0.0)
def prepare(raw,**kw):
    o=dict(BASE,**kw); g=c.prepare(raw,**{k:v for k,v in o.items() if k!="field"})
    fl="Tu" if (o["law"]=="usual" and o["field"]=="T") else o["field"]
    for y in g: y["Tc"]=y["C"][fl]; y["q"]=o["gas"]
    return g
def uv(U,la,q):
    u=(np.log(U/q/.5))/SU; v=(la-np.log(q)-np.log(9e-11))/SV
    return np.clip(u,UR[0],UR[-1]),np.clip(v,VR[0],VR[-1]),(u>UR[0])&(u<UR[-1])
def selA(gal,**cut):
    s=c.selA(gal,**cut); n=c.CUTA["nmin"]; k0={x["name"]:x["keep"] for x in gal}; s={k:v&k0[k] for k,v in s.items()}; return {k:v for k,v in s.items() if v.sum()>=n}
LA,SI,ACC=c.LA,c.SI,c.ACC
def gridA(gal,sel,mode="base",full=False):
    D=[];S=[];nm=[]
    for x in gal:
        if x["name"] not in sel: continue
        k=sel[x["name"]]; st=x["Yd"]*x["d"][k]+x["Yb"]*x["b"][k]; b=x["g"][k]+st; gN=b/x["R"][k]*ACC; fs=np.mean(st/b); fg=np.mean(x["g"][k]/b); C=x["Tc"][:,k]
        r=np.maximum(x["e"][k]/x["V"][k],0.03); w=1/r**2; w/=w.sum(); y=np.log10(x["V"][k]**2/x["R"][k]*ACC)
        u,v,_=uv(x["Yd"],LA,x["q"]); Tm=(C@w)@basis(np.full(len(LA),u),v)
        D.append((w*y).sum()-(np.array([(w*c.lng(gN,0,x["sN"],a,x["law"])[0]).sum() for a in LA])+Tm)/LN10)
        q=(w*c.lng(gN,0,x["sN"],np.log(1e-10),x["law"])[1]).sum(); u,v,_=uv(x["Yd"],np.log(1e-10),x["q"]); tu=(C@w)@dbasis(u,v)/SU
        ic=np.radians(x["inc"]); s2=(x["eD"]/x["D"]/LN10)**2+(2/np.tan(ic)*np.radians(x["einc"])/LN10)**2
        s2+=((q*fs+tu)*0.1)**2+(q*fg*0.1/LN10)**2+(2/LN10)**2*(w*r**2).sum()/max(1,k.sum()/3)
        S.append(s2); nm.append(x["name"])
    D=np.array(D);S=np.array(S)
    if mode=="base": v=S[:,None]+SI[None]**2; L=np.log(v)[:,None,:]+D[:,:,None]**2/v[:,None,:]
    elif mode=="equal": L=(D[:,:,None]/0.1)**2
    else: L=np.abs(D[:,:,None])/0.1
    return (L,nm,D,S) if full else (L,nm)
peak=c.peak
def fitA(gal,sel,mode="base"): return peak(gridA(gal,sel,mode)[0].sum(0),LA)
class Pack(c.Pack):
    def __init__(s,gal,emax=0.10,sub=None,Qmax=2):
        G_=[]
        for x in gal:
            if x["Q"]>Qmax or c.RAWINC[x["name"]]<30 or (sub and not sub(x)): continue
            b0=x["g0"]+0.5*x["d0"]+0.7*x["b0"]; k=(x["ecut"]<=emax)&(b0>0)&(x["g"]+x["Yd"]*x["d"]+x["Yb"]*x["b"]>0)&x["keep"]
            if k.sum(): G_.append((x,k))
        s.N=len(G_); s.names=[x["name"] for x,_ in G_]; n=np.array([k.sum() for _,k in G_]); s.n=n
        s.st=np.concatenate([[0],np.cumsum(n)[:-1]]); s.id=np.repeat(np.arange(s.N),n)
        cat=lambda q:np.concatenate([x[q][k] for x,k in G_]); one=lambda q:np.array([x[q] for x,_ in G_],float)
        s.R=cat("R"); s.V=cat("V"); s.e=cat("e"); s.g=cat("g")/s.R*ACC; s.d=cat("d")/s.R*ACC*one("Yd")[s.id]; s.b=cat("b")/s.R*ACC*one("Yb")[s.id]
        s.C=np.concatenate([x["Tc"][:,k] for x,k in G_],1); s.Y=one("Yd"); s.q=G_[0][0]["q"]
        s.sD=np.sqrt(np.log1p((one("eD")/one("D"))**2)); s.i0=np.radians(one("inc")); s.ei=np.radians(one("einc"))
        s.sN=G_[0][0]["sN"]; s.law=G_[0][0]["law"]; s.lR=np.log(s.R/ACC); s.wl=0.1*LN10; s.t=np.zeros((s.N,4)); s.Vf=s.V
    def pred(s,t,la,jac=True):
        id=s.id; yd=np.exp(s.wl*t[:,0])[id]*s.d; yb=np.exp(s.wl*t[:,1])[id]*s.b
        gN=np.maximum(s.g+yd+yb,0.02*(yd+yb)+1e-16); lg,q=c.lng(gN,0,s.sN,la,s.law)
        u,v,inn=uv(s.Y*np.exp(s.wl*t[:,0]),la,s.q); v=np.full(s.N,v); lg=lg+(basis(u,v)[:,id]*s.C).sum(0)
        inc=np.maximum(s.i0+s.ei*t[:,3],0.05)
        V=np.exp(0.5*(lg+s.lR)+(0.5*s.sD*t[:,2]+np.log(np.abs(np.sin(inc)))-np.log(np.sin(s.i0)))[id])
        if not jac: return V
        z=0.5*q*s.wl/gN*V; dT=(dbasis(u,v)[:,id]*s.C).sum(0)*(inn*s.wl/SU)[id]
        return V,(z*yd+0.5*V*dT,z*yb,0.5*V*s.sD[id],V*(s.ei/np.tan(inc))[id])
fitB=c.fitB; kap=c.kap
