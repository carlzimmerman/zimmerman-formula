"""measurement of the stretch strength"""
import sys,os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","..","HFL1_halo_flattening")); sys.dont_write_bytecode=True
from nb import *
import hfl1_template as H1
RREF={0:228.1,1:210.1,2:192.6}; ZB={.3:0,.5:1,.7:2}
_B=H1.load(); BINS={(zb,mb):(_B["red",zb,mb]["r"]/_B["red",zb,mb]["r200"]*RREF[zb],_B["red",zb,mb]["ok"]/_B["red",zb,mb]["e"]**2) for zb in range(3) for mb in range(3)}
WB={k:1/H1.PR["red"][k[0]][k[1]][1]**2 for k in BINS}
ND=48; _i=np.arange(ND)+.5; _c=1-_i/ND; _p=np.pi*(1+5**.5)*_i; DIRS=np.c_[np.cos(_p)*np.sqrt(1-_c**2),np.sin(_p)*np.sqrt(1-_c**2),_c]
def frame(n):
    u=np.cross(n,[0,0,1.] if abs(n[2])<.9 else [1.,0,0]); u/=np.linalg.norm(u); return u,np.cross(n,u)
FR=[frame(n) for n in DIRS]
RG=np.geomspace(1.,600,129)
def shellproj(r,m,Rg=RG):
    """projected mass inside Rg of thin round shells (radius r, mass m), exact"""
    o=np.zeros(len(Rg)); 
    for i,R in enumerate(Rg): o[i]=(m*np.where(r<=R,1,1-np.sqrt(np.clip(1-(R/np.maximum(r,1e-9))**2,0,1)))).sum()
    return o
def template(r,m,rad):
    """T(rad) from the mean-over-sight-lines projection of round shells r,m"""
    M2=shellproj(r,m); L=np.log(RG); Re=np.sqrt(RG[1:]*RG[:-1]); ar=np.pi*np.diff(RG**2); S0=np.diff(M2)/ar
    I=np.concatenate([[0],np.cumsum(S0*np.diff(RG**4)/4)])+M2[0]*RG[0]**2/(2*np.pi)   # Int r^3 S0 dr to RG
    Ie=.5*(I[1:]+I[:-1]); Le=np.log(Re); hw=.16
    out=[]
    for R in rad:                                  # slope and value from a local straight-line fit in log
        w=np.exp(-.5*((Le-np.log(R))/hw)**2); s,c=np.polyfit(Le-np.log(R),np.log(S0+1e-30),1,w=np.sqrt(w)*1.); S=np.exp(c); out.append((s*S-6*S+24*np.interp(np.log(R),Le,Ie)/R**4)/4)
    return np.array(out)
STEP=1.186**.5
def S2S(X,Y,m,rad):
    """complex S(rad) of points in projection, S=A/4"""
    R2=X*X+Y*Y; R=np.sqrt(R2); o=np.argsort(R); R=R[o]; z2=((X+1j*Y)**2/np.maximum(R2,1e-12))[o]*m[o]
    c0=np.concatenate([[0],np.cumsum(z2)]); c1=np.concatenate([[0],np.cumsum(z2*R*R)])
    lo,hi,mi=(np.searchsorted(R,rad*q) for q in (1/STEP,STEP,1)); S2=2*(c0[hi]-c0[lo])/(np.pi*rad**2*(STEP**2-STEP**-2))
    return (-S2+6*c1[mi]/np.pi/rad**4)/4
def measure(x,c,m,z,half,rm=None,mm=None,outcut=None,tfac=1.,dirs=None):
    """x cold elements, m mass each, half bool; rm,mm round shells added to S0; outcut: drop elements inside; -> f1,f2 (3 mass bins, dirs)"""
    y=x-c; r=np.sqrt((y**2).sum(1)); s=r<630
    if outcut: s&=r>outcut
    y=y[s]; r=r[s]; hf=half[s]; mp=np.full(len(r),m*tfac); zb=ZB[z]; fr=FR if dirs is None else dirs
    if rm is None: rs,ms=r,mp
    else: rs,ms=np.r_[r,rm],np.r_[mp,mm]
    o=np.zeros((2,3,len(fr)),complex); rad=[BINS[zb,b][0] for b in range(3)]; Ts=[template(rs,ms,q) for q in rad]
    for k,(u,w) in enumerate(fr):
        X,Y=y@u,y@w
        for h_ in (0,1):
            q=hf if h_ else ~hf; allr=np.concatenate(rad); S=np.split(S2S(X[q],Y[q],2*mp[q],allr),np.cumsum([len(i) for i in rad])[:-1])
            for b in range(3): wt=BINS[zb,b][1]*rad[b]**2; o[h_,b,k]=np.nansum(wt*S[b]*Ts[b])/np.sum(wt*Ts[b]**2)
    return o
def stars_shells(mb): r=np.geomspace(.05,630,500); M=mb*(r/(r+RST))**2; return np.sqrt(r[1:]*r[:-1]),np.diff(M)
def B_shells(z,a0): r=np.geomspace(.05,R3(z),400); M=M3(r,Mb(z),a0); return np.r_[r[0],np.sqrt(r[1:]*r[:-1])],np.r_[M[0],np.diff(M)]
if __name__=="__main__":
    print({k:(v[0].round(0)[[0,-1]],int((v[1]>0).sum())) for k,v in BINS.items()})
    rng=np.random.default_rng(3); N=400000; u=rng.random(N); rr=np.linspace(0,60,4000); mu=np.log(1+rr)-rr/(1+rr); r=np.interp(u*mu[-1],mu,rr)*35; n=rng.normal(size=(N,3)); n/=np.linalg.norm(n,axis=1)[:,None]; x0=r[:,None]*n; half=rng.random(N)<.5
    for e in (0,.05,.1,.2):
        q=(1-e)/(1+e); x=x0*np.array([q**-.5,q**.5,1]); fr=[(np.array([1.,0,0]),np.array([0,1.,0])),(np.array([np.cos(.5),np.sin(.5),0]),np.array([-np.sin(.5),np.cos(.5),0]))]
        for z in (.3,.7): f=measure(x,np.zeros(3),1e6,z,half,dirs=fr); print("stretch e",e,"z",z,"read back",f.mean(0)[:,0].round(4),"turned 0.5 rad: |f|",abs(f.mean(0)[:,1]).round(4),"angle",np.angle(f.mean(0)[0,1])/2)
