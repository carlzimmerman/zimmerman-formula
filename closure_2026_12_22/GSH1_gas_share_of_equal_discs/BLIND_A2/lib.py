import os
os.environ.setdefault("OMP_NUM_THREADS","1")
import csv, re, json, math
import numpy as np
from scipy.special import iv, kv
BASE="BLIND_FOLDER/"
PROJ="REPO/"
SGA=PROJ+"_external_data/dtf1_desi_tf/sga.csv"
SPARC=PROJ+"real_research/data/SPARC_Lelli2016c.mrt"
G=4.30091e-6      # kpc km^2/s^2/Msun
KPC=3.0856775814913673e19
A0={"canonical":9.36e-11,"alt":1.13e-10}
C0,C1,KS=3.42152,0.75474,0.53245
def a0k(foot): return A0[foot]*KPC/1e6   # (km/s)^2/kpc
# ---------- thin discs -------------
def freeman(r,M,Rd):
    y=np.maximum(np.asarray(r,float)/(2*Rd),1e-6)
    S0=M/(2*np.pi*Rd**2)
    yy=np.minimum(y,300)
    return 4*np.pi*G*S0*Rd*yy**2*(iv(0,yy)*kv(0,yy)-iv(1,yy)*kv(1,yy))
# cone disc S=(1-R/R0)+ : V^2/(G R0)=4 int_0^min(u,1) a^2 arccosh(1/a)/sqrt(u^2-a^2) da
_ug=np.concatenate([np.linspace(0,2,2001)[1:],np.geomspace(2,1000,400)[1:]])
def _cone():
    t,w=np.polynomial.legendre.leggauss(400)
    out=[]
    for u in _ug:
        # a=u sin th, th in 0..asin(min(1,1/u))
        tm=np.pi/2 if u<=1 else np.arcsin(1/u)
        # cluster nodes to the end: th=tm*(1-(1-s)^2)
        s=0.5*(t+1); ws=0.5*w
        th=tm*(1-(1-s)**2); jac=tm*2*(1-s)
        a=np.minimum(u*np.sin(th),1.0)
        a=np.maximum(a,1e-12)
        out.append(4*np.sum(ws*jac*a**2*np.arccosh(np.maximum(1/a,1.0))))
    return np.array(out)
_cg=_cone()
def cone(u):
    u=np.asarray(u,float)
    return np.where(u>1000,np.pi/3/np.maximum(u,1e-9),np.interp(u,np.concatenate([[0],_ug]),np.concatenate([[0],_cg])))
def lin_disc(r,R,S):
    """V^2 at r of a thin disc with piecewise linear S at nodes R (R[0]=0, S[-1]=0). R in kpc, S in Msun/kpc^2"""
    R=np.asarray(R,float); S=np.asarray(S,float)
    sl=np.diff(S)/np.diff(R)
    nxt=np.concatenate([sl[1:],[0.0]])
    dj=nxt-sl; Rj=R[1:]; cj=Rj*dj
    r=np.asarray(r,float)
    return (G*(cj*Rj)[None,:]*cone(r[:,None]/Rj[None,:])).sum(1)
def gas_nodes(rk,S):
    """profile (kpc, Msun/pc^2) -> nodes; flat inside first ring, exponential tail outside"""
    rk=np.asarray(rk,float); S=np.maximum(np.asarray(S,float),0)
    rl=rk[-1]
    if len(rk)>1 and S[-1]>0 and S[-2]>S[-1]: h=(rk[-1]-rk[-2])/math.log(S[-2]/S[-1])
    else: h=0.5*rl
    h=min(max(h,0.1*rl),0.5*rl)
    q=np.array([0.25,0.5,0.75,1,1.5,2,2.5,3,4,5,6]); tail=S[-1]*np.exp(-q); tail[-1]=0
    R=np.concatenate([[0],rk,rl+h*q]); SS=np.concatenate([[S[0]],S,tail])
    return R,SS*1e6
def nodes_mass(R,S):
    # exact integral of 2 pi R S for linear pieces
    a,b=R[:-1],R[1:]; Sa,Sb=S[:-1],S[1:]; m=(Sb-Sa)/(b-a); c=Sa-m*a
    return float(np.sum(2*np.pi*(c*(b**2-a**2)/2+m*(b**3-a**3)/3)))
# ---------- models -----------
def law_v2(r,b,foot):
    a=a0k(foot); return 0.5*(b+np.sqrt(b*b+4*a*r*b))
_lM=np.linspace(9.0,15.5,1301)
def moster(lM):
    M1,N,be,ga=10**11.590,0.0351,1.376,0.608
    M=10**lM; return np.log10(2*N*M/((M/M1)**-be+(M/M1)**ga))
_mo=moster(_lM)
def lMhalo_star(lms): return np.minimum(np.interp(lms,_mo,_lM),14.0)
def nfw_v2(r,lM):
    h=0.7; H=70.0/1000 # km/s/kpc
    M=10**lM
    rhoc=3*H*H/(8*np.pi*G)
    R200=(3*M/(4*np.pi*200*rhoc))**(1/3)
    c=10**(0.905-0.101*np.log10(M*h/1e12))
    x=np.asarray(r)*c/R200
    mu=lambda y: np.log(1+y)-y/(1+y)
    return G*(1-0.157)*M*mu(x)/mu(c)/np.asarray(r)
def mid(m):
    m=np.clip(m,8.5,11.5)
    return -0.15402049609730972*m*m+2.630216849699691*m-10.999933387684958
def lMhalo_count(m):
    # halo follows total ordinary mass: star mass a galaxy with the USUAL gas share would have at this m, then Moster
    return lMhalo_star(m-np.log10(1+10**mid(m)))
MODELS=["law_canonical","law_alt","halo_star","halo_ordinary"]
def model_v2(name,r,b,lms,m):
    if name.startswith("law_"): return law_v2(r,b,name[4:])
    if name=="halo_star": return b+nfw_v2(r,lMhalo_star(lms))
    if name=="halo_ordinary": return b+nfw_v2(r,lMhalo_count(m))
# ---------- reading ------------
def viz(fn):
    L=[l.rstrip("\n") for l in open(fn) if l.strip() and not l.startswith("#")]
    h=L[0].split("\t"); return [dict(zip(h,[c.strip() for c in l.split("\t")])) for l in L[3:]]
def fl(s):
    try: return float(s)
    except Exception: return float("nan")
def norm(n):
    n=n.upper().replace(" ","").replace("_","")
    mm=re.match(r"^(NGC|UGC|UGCA|IC|DDO|PGC|ESO|KK98-|F)0*(\d.*)$",n)
    return (mm.group(1)+mm.group(2)) if mm else n
def sparc_names():
    out=[];go=False
    L=open(SPARC).read().split("\n")
    idx=[i for i,l in enumerate(L) if l.startswith("-----")]
    for l in L[idx[-1]+1:]:
        if l.strip(): out.append(norm(l.split()[0]) if not l.split()[0]=="CamB" else "CAMB10")
    return set(out)
def load_sga():
    cols=["ra","dec","ba","d26","r_sma50","g_mag_sb26","r_mag_sb26","z_leda","ebv","flux_r","sersic","sma_sb26","flux_g","shape_r"]
    npz=BASE+"work/sga.npz"
    if os.path.exists(npz):
        z=np.load(npz,allow_pickle=False); return {k:z[k] for k in z.files}
    A={c:[] for c in cols}; g=[];t=[]
    with open(SGA) as f:
        for r in csv.DictReader(f):
            for c in cols: A[c].append(fl(r[c]))
            g.append(r["galaxy"]); t.append(r["morphtype"])
    A={c:np.array(v) for c,v in A.items()}; A["galaxy"]=np.array(g); A["morph"]=np.array(t)
    np.savez(npz,**A); return A
def sep_arcsec(ra,dec,RA,DE):
    d=np.radians; s=np.sin(d(DE-dec)/2)**2+np.cos(d(dec))*np.cos(d(DE))*np.sin(d(RA-ra)/2)**2
    return np.degrees(2*np.arcsin(np.sqrt(s)))*3600
