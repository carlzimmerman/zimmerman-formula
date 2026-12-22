"""SYN18 R5: this law's vertical pull at the Sun, 1.1 kpc up, on RKZ2's four halo-free census rows; and, as information, the Milky Way's curve against the round relation.
python3 -B syn18_mw.py part <row 0-4> -> $SYN18_SCRATCH/mw_<row>.json ; python3 -B syn18_mw.py show -> syn18_mw.out.   Any axisymmetric density. Information only; kappa = 1/2 FITTED; footings never pooled."""
import os,sys,json,io,contextlib,importlib.util,numpy as np
for v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[v]="1"
sys.dont_write_bytecode=True; HERE=os.path.dirname(os.path.abspath(__file__)); REPO=os.path.abspath(os.path.join(HERE,*[".."]*3)); SC=os.environ["SYN18_SCRATCH"]; arg=sys.argv[1:]; sys.argv=["x"]
from syn18_disc import rker,boost,law,NF
RK=REPO+"/closure_2026_12_07/RKZ2_vertical_bracket_halo_free_rows/rkz2.py"
def rkz2():
    sys.argv=[RK,REPO,"stage1"]; s=open(RK).read(); s=s[:s.index("def dist(")]; G={"__file__":RK,"__name__":"rkz2"}
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(s,RK,"exec"),G)
    return G
def nodes(lo,hi,h,g=.12):
    """increasing nodes from lo to hi, step min(h, g x): fine near zero"""
    x=[max(lo,0.)]; s=max(lo,.004)
    while x[-1]<hi: x.append(x[-1]+min(h,max(g*x[-1],.004)))
    return np.array(x)
def pull(rho,R0,z0,a0s,Gc,dl=.25,lmin=.02,lmax=800.,step=.4,Rm=60.,zm=12.,f=1):
    """extra (R,z) pull at (R0,z0) toward centre and plane for each a0, and the same sum with the law switched to 'V = g' (must give Newton's field)"""
    N=NF[f]; out=np.zeros((len(a0s)+1,2))
    for l in np.exp(np.arange(np.log(lmin),np.log(lmax)+dl,dl)):
        n=14; S=(np.floor(R0/(step*l))+np.arange(-n,n+1)+.5)*step*l; S=S[S>0]; wS=np.where(S<.6*step*l,step*l*11/12,step*l); m=int(5.4/step); z=(np.floor(z0/(step*l))+np.arange(-m,m+1)+.5)*step*l; z=z[z>0] if z0<5.4*l else z; wz=np.full(len(z),step*l)
        X=nodes(max(S[0]-5.5*l,0),min(S[-1]+5.5*l,Rm),min(.25*l,.6)); wX=np.gradient(X); wX[0]*=.5 if X[0]==0 else 1; Z=nodes(max(z[0]-5.5*l,0),min(z[-1]+5.5*l,zm),min(.25*l,.25),.15); wZ=np.gradient(Z); wZ[0]*=1
        if len(X)<3 or len(Z)<3 or X[0]>=Rm: continue
        XX,ZZ=np.meshgrid(np.maximum(X,1e-4),Z,indexing="ij"); r=rho(XX,ZZ)*4*np.pi*Gc; t=l*l; k0,k1,_,_=rker(S[:,None],np.maximum(X,1e-4)[None],t); k0,k1=k0*X*wX,k1*X*wX
        a,b=z[:,None]-Z[None],z[:,None]+Z[None]; ea,eb=np.exp(-a*a/2/t),np.exp(-b*b/2/t); c=wZ/np.sqrt(2*np.pi)/l; G0=(c*(ea+eb)).T; G1=(c*(-a*ea-b*eb)/t).T; gR=-N*t*(k1@r@G0); gz=-N*t*(k0@r@G1)
        q0,q1,q2,q3=rker(R0,S,t); w=S*wS; em,ep=np.exp(-(z0-z)**2/2/t),np.exp(-(z0+z)**2/2/t); c=wz/np.sqrt(2*np.pi)/l; g0=c*(em+ep); gd=c*(-(z0-z)*em+(z0+z)*ep)/t; ge=c*(-(z0-z)*em-(z0+z)*ep)/t; g2=c*(((z0-z)**2/t-1)*em-((z0+z)**2/t-1)*ep)/t
        for i,a0 in enumerate(list(a0s)+[None]):
            f_=1. if a0 is None else boost(np.hypot(gR,gz)/a0,f); A,B=f_*gR,f_*gz; out[i]+=-N*t*dl*np.array([(q3*w)@(A@g0)+(q1*w)@(B@gd),(q2*w)@(A@ge)+(q0*w)@(B@g2)])
    return out
if __name__=="__main__" and arg[0]=="part":
    G=rkz2(); FB=G["FB"]; i=int(arg[1]); tag=(G["ROWS"]+[("McMillan","mcm")])[i][1]; rho,_=FB.census_density(tag); ACC=G["ACC"]; a0=[G["A0_SI"][f]/ACC for f in G["FOOT"]]; o={"tag":tag}
    T=G["F"][f"N__{tag}"]; N=lambda R,z:(-float(T["iR"](np.array([[R,z]]))[0])/ACC,-float(T["iz"](np.array([[R,z]]))[0])/ACC); u=G["KZ_UNIT"]/ACC
    for z in (1.1,2.0):
        e=pull(rho,G["R0"],z,a0,G["G"]); n=N(G["R0"],z); o[f"K{z}"]=dict(newton=n[1]/u,check=e[2][1]/u,extra=[float(e[k][1]/u) for k in (0,1)])
        if z==1.1: e2=pull(rho,G["R0"],z,a0,G["G"],dl=.18,step=.3,lmin=.012); o["fine"]=[float(e2[k][1]/u) for k in (0,1,2)]
    o["curve"]={}
    for R in (5.,8.122,12.,16.):
        e=pull(rho,R,1e-6,a0,G["G"]); n=N(R,0.)[0]; o["curve"][R]=dict(newton=n,check=float(e[2][0]),v=[float(np.sqrt(R*(n+e[k][0]))) for k in (0,1)],round=[float(np.sqrt(R*a0[k]*law(n/a0[k]))) for k in (0,1)])
    json.dump(o,open(f"{SC}/mw_{i}.json","w")); print(i,o,flush=True)
