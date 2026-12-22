#!/usr/bin/env python3
"""NWT31R library, written blind (only FROZEN_CRITERIA_NWT31.md and CANDIDATES.md of the lane had been read). Own model and own graders.
Read from disk as data or response tables, nothing from NWT31: SPARC (rotmod files and the Lelli table), X-COP fits files, Lovisari groups,
nwt28_budget.json (counted M_200), NWT29's cache/response.npz + kids.npz (the KRR harness as a matrix) and li.npz (Li et al. as a matrix).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
import glob, json, math, warnings; import numpy as np
warnings.filterwarnings("ignore",message=".*encountered in matmul")
HERE=os.path.dirname(os.path.abspath(__file__)); NW=os.path.join(HERE,".."); REPO=os.path.abspath(os.path.join(HERE,"..","..","..")); DATA=os.path.join(REPO,"real_research","data")
A0={"canonical":9.3603e-11,"alt":1.1312e-10}; FEET=tuple(A0); GSI,MS,KPC=6.6743e-11,1.98847e30,3.0856775814913673e19
Gk=GSI*MS/KPC/1e6                       # kpc (km/s)^2 / Msun
QK={f:a*KPC**2/(GSI*MS) for f,a in A0.items()}     # a0 r^2/G in Msun with r in kpc
FC=0.8444444; FB=5.41; H,OM=70.,.315
J=json.load(open(os.path.join(NW,"NWT28_halo_budget","nwt28_budget.json"))); LB=np.array(J["lgMb"]); LR=np.array(J["lgM200"]["a"])-LB
def rhoc(z): return 3*(H/1e3)**2*(OM*(1+z)**3+1-OM)/(8*math.pi*Gk)     # Msun/kpc^3
mu=lambda x:np.log1p(x)-x/(1+x)
def duffy(M,z): return 5.71*(M/(2e12/.7))**-.084*(1+z)**-.47
def m200(Mb): return Mb*10**np.interp(np.log10(Mb),LB,LR)
def law(M,r,f): return .5*M+np.sqrt(.25*M*M+M*QK[f]*r*r)       # kpc
def contract(D,Mb,kind="C20"):
    """D(r): lump before contraction; Mb(r): baryons really there; the lump would have carried D/5.41 of baryons."""
    if kind is None: return D
    if kind=="C20":
        eta=np.maximum(Mb,0)/np.maximum(D/FB,1e-300); return D*(.45+.38*(eta+1.16)**.53)
def lump(M,r,z,s=1.,cf=.8,out=None):
    """cold mass inside r (kpc) of a lump of total mass M; cut at R200, or carried on to out*R200"""
    c=cf*duffy(M,z); R2=(3*M/(800*math.pi*rhoc(z)))**(1/3); return s*FC*M*mu(np.minimum(r,R2*(out or 1.))*c/R2)/mu(c)
def cold(Mb,r,z,s=1.,cf=.8,con="C20",Mbr=None,out=None,M=None):
    return contract(lump(m200(Mb) if M is None else M,r,z,s,cf,out),Mb if Mbr is None else Mbr,con)
ARMS=("max","bc","law","law+c")
def combine(arm,L,N,C): return {"max":np.maximum(L,N+C),"bc":N+C,"law":L,"law+c":L+C}[arm]
def total(arm,f,Mb,r,z,**k): return combine(arm,law(Mb,r,f),Mb*np.ones_like(r),0. if arm=="law" else cold(Mb,r,z,**k))
# ---- SPARC
U=np.round(np.arange(.30,1.2001,.01),2); T={}
for l in open(os.path.join(DATA,"SPARC_Lelli2016c.mrt")):
    w=l.split()
    if len(w)==19:
        try: T[w[0]]=(float(w[7]),float(w[13]))
        except ValueError: pass
S=[]
for fn in sorted(glob.glob(os.path.join(DATA,"sparc_data","*_rotmod.dat"))):
    a=np.atleast_2d(np.loadtxt(fn)); L36,MHI=T[os.path.basename(fn)[:-11]]; r=a[:,0]; v2=(a[:,3]*abs(a[:,3]))[:,None]+U*(a[:,4]**2)[:,None]+1.4*U*(a[:,5]**2)[:,None]
    S.append(dict(n=os.path.basename(fn)[:-11],r=r[:,None],Mo=a[:,1]**2*r/Gk,Mb=v2*r[:,None]/Gk,w=(np.maximum(a[:,1],1)/np.maximum(a[:,2],1))**2,Mt=1e9*(U*L36+1.33*MHI)[None,:]))
def sparc(arm,f,det=False,ds=None,dc=None,**k):
    """rms in dex of g_obs/g_model, one stellar mass-to-light node per galaxy, weights (V/eV)^2. ds, dc: per-galaxy factors on lump mass and concentration"""
    num=den=0.; o=[]
    for i,q in enumerate(S):
        Mb=np.maximum(q["Mb"],0); ok=(q["Mb"]>0)&(q["Mo"]>0)[:,None]; kk=dict(k)
        if ds is not None: kk["s"]=kk.get("s",1.)*ds[i]
        if dc is not None: kk["cf"]=kk.get("cf",.8)*dc[i]
        C=0. if arm=="law" else cold(q["Mt"],q["r"],0.,Mbr=Mb,**kk); m=combine(arm,law(Mb,q["r"],f),Mb,C)
        e=np.where(ok,np.log10(np.maximum(q["Mo"],1e-30))[:,None]-np.log10(np.maximum(m,1e-30)),0); W=np.where(ok,q["w"][:,None],0); a=(W*e*e).sum(0); b=W.sum(0); j=int(np.argmin(a/np.maximum(b,1e-30))); num+=a[j]; den+=b[j]
        if det: o.append((q["n"],a[j],b[j],U[j]))
    return (math.sqrt(num/den),o) if det else math.sqrt(num/den)
# ---- KRR through the response matrix (3000 radii in Mpc)
class KRR:
    def __init__(s):
        Z=np.load(os.path.join(NW,"NWT29_joint_lenses","cache","response.npz")); s.Z={k:Z[k] for k in Z.files}; s.RG=s.Z["RG"]*1e3; s.IX=s.Z["IX"]; s.d=s.Z["d"]; s.P=np.linalg.inv(s.Z["COV"][np.ix_(s.IX,s.IX)])
    def parts(s,q,fun,dlg=0.,funh=None,funn=None):
        """fun(Mb, r kpc) -> enclosed mass; returns lens, neighbour, host, point terms (60 numbers each)"""
        Z=s.Z; st=lambda F,lg:np.diff(F(10**(float(lg)+dlg),s.RG),prepend=0.); L=np.zeros(60); N=np.zeros(60); Ho=np.zeros(60)
        for k,lg in enumerate(Z["lgl"]):
            v=Z["L15"]@st(fun,lg)
            for b in range(4): L[15*b:15*b+15]+=Z["WL"][k][b]*v
        for k,lg in enumerate(Z["lgn"]): N+=(Z["NBA"][q,k]@st(funn or fun,lg)).reshape(60)
        for b in range(4): Ho[15*b:15*b+15]+=Z["HOST"][b]@st(funh or fun,Z["HM"][b])
        return L,N,Ho,Z["PTA"][q].reshape(60)
    def chi2(s,m): r=(s.d-m)[s.IX]; return float(r@s.P@r)
class LI:
    def __init__(s):
        L=np.load(os.path.join(NW,"NWT29_joint_lenses","cache","li.npz")); s.L={k:L[k] for k in L.files}; L=s.L; s.RG=L["RG"]*1e3; s.ii=L["ALL"]; s.d=L["D1"]; s.C=L["C1"]; s.P=np.linalg.inv(s.C[np.ix_(s.ii,s.ii)])*(64-len(s.ii)-2)/63; s.R=L["Rl"]
    def parts(s,fun,case="A",dlg=0.):
        L=s.L; st=lambda m:np.diff(fun(m,s.RG),prepend=0.); a=np.zeros(len(s.d)); b=np.zeros(len(s.d))
        for w,u in zip(L["W1_"+case],L["u1"]):
            if w>0: a+=w*(L["TL"]@st(10**(u+dlg)))
        for w,u,Th in zip(L["W2_"+case],L["u2"],L["TH"]):
            if w>0: b+=.013*w*(Th@st(3*10**(u+dlg)))
        return a,b
    def chi2(s,m): r=(s.d-m)[s.ii]; return float(r@s.P@r)
    def level(s,m):
        g=s.L["G1M"]; Ci=np.linalg.inv(s.C[np.ix_(g,g)]); w=m[g]@Ci@m[g]; return float(m[g]@Ci@s.d[g]/w),float(w**-.5)
