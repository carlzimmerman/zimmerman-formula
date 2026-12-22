"""R1: own field solver (finite volumes in ln r and u = cos theta, Newton-type steps) and own enclosed masses. No observed speed is used here.
Writes r1_mass.npz: for each galaxy the mass inside a sphere (stars, gas, bulge), gas-layer terms; and, with argument 'field', r1_field_NAME.npz in fields/."""
import os,sys
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(H,"..","D2_independent_repeat"))
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl
import d2_core as K, d2_gas as Q
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS"): os.environ[k]="1"
from scipy.special import erf
G4=Q.G4; U=K.U; nu=K.nu; ML=10**K.MLT; AT=10**K.A0T
def load(sets):
    """SPARC rows of the sets asked for; same cuts as D2 (quality 1-2, inclination 30 or more, so that SPLIT.tsv is complete)"""
    want={l.split("\t")[0]:l.split("\t")[1].strip() for l in open(os.path.join(K.L,"SPLIT.tsv"))}; out=[]
    for l in open(os.path.join(K.DATA,"SPARC_Lelli2016c.mrt")):
        f=l.split()
        if len(f)<18 or want.get(f[0]) not in sets: continue
        nm=f[0]; D,eD,_,i,ei,LL,_,_,_,Rd,SBd,MHI=map(float,f[2:14])
        if int(f[17])>2 or i<30: print("cut",nm); continue
        d=np.loadtxt(os.path.join(K.DATA,"sparc_data",nm+"_rotmod.dat"),ndmin=2); T=np.load(os.path.join(K.TAB,nm+".npz"))["T"]; assert T.shape[2]==len(d)
        fin=np.isfinite(T).all((0,1)); T=np.where(np.isfinite(T),T,0)
        out.append(dict(nm=nm,set=want[nm],fD=f[4],D=D,eD=eD,i=i,ei=ei,Rd=Rd,SBd=SBd,MHI=MHI,R=d[:,0],V=d[:,1],e=d[:,2],vg=d[:,3]*abs(d[:,3]),vd=d[:,4]*abs(d[:,4]),vb=d[:,5]*abs(d[:,5]),sb=d[:,6],T=T,fin=fin))
    return out
def stars(g):
    """surface density of the disc at mass-to-light 1 [Msun/kpc^2]; flat inside the first point, exponential beyond the last lit point"""
    R=g["R"]; p=g["sb"]>0
    if p.sum()<2: return lambda q:np.zeros_like(q)
    x,y=R[p],np.log(g["sb"][p]*1e6)
    return lambda q:np.where(q<x[-1]+10*g["Rd"],np.exp(np.interp(q,x,y)-np.maximum(q-x[-1],0)/g["Rd"]),0)
def bulge(g):
    R=np.append(0,g["R"]); m=np.append(0,np.maximum.accumulate(np.maximum(g["vb"],0)*g["R"]/G4))
    return lambda q:np.where(q<R[1],m[1]*(q/R[1])**3,np.interp(q,R,m))
def enclosed(g,gr,S,h):
    """mass inside a sphere of radius r at the data radii: disc 0.196 Rd^0.633 exponential in height, gas a Gaussian layer of rms height h(R); also the thin-ring versions"""
    f=stars(g); q=np.linspace(0,g["R"][-1],6001); q=(q[1:]+q[:-1])/2; dq=q[1]-q[0]; zd=.196*g["Rd"]**.633; ss=f(q)*2*np.pi*q*dq
    sg=np.interp(q,gr.r,S)*2*np.pi*q*dq; hh=np.interp(q,gr.r,h); o=[]
    for r in g["R"]:
        k=q<r; z=np.sqrt(r*r-q[k]**2); o.append([(ss[k]*(1-np.exp(-z/zd))).sum(),(sg[k]*erf(z/np.sqrt(2)/hh[k])).sum(),ss[k].sum(),sg[k].sum()])
    return np.array(o).T
class Solve:
    def __init__(s,r0,r1,nr=150,nu_=44):
        s.nr,s.nu=nr,nu_; s.xf=np.linspace(np.log(r0),np.log(r1),nr+1); s.dx=s.xf[1]-s.xf[0]; s.xc=(s.xf[1:]+s.xf[:-1])/2
        s.uf=np.linspace(0,1,nu_+1)**2; s.uc=(s.uf[1:]+s.uf[:-1])/2; s.du=np.diff(s.uf); s.dc=np.diff(s.uc); s.rf,s.rc=np.exp(s.xf),np.exp(s.xc)
        I=np.arange(nr*nu_).reshape(nr,nu_); s.a=np.append(I[:-1].ravel(),I[:,:-1].ravel()); s.b=np.append(I[1:].ravel(),I[:,1:].ravel()); s.last=I[-1]
        s.gr=s.rf[1:,None]*s.du/s.dx; s.gu=s.rc[:,None]*(1-s.uf[1:-1]**2)*s.dx/s.dc; s.lu=None
    def fields(s,P):
        dr=np.vstack([np.diff(P,axis=0)/s.dx,-2*P[-1:]/s.dx])/s.rf[1:,None]; du=np.diff(P,axis=1)/s.dc*np.sqrt(1-s.uf[1:-1]**2)/s.rc[:,None]
        cu=np.pad(du,((0,0),(1,1))); cu=(cu[:,1:]+cu[:,:-1])/2; cr=np.vstack([dr[:1]*0,dr]); cr=(cr[1:]+cr[:-1])/2
        tu=np.vstack([(cu[1:]+cu[:-1])/2,cu[-1:]]); tr=(cr[:,1:]+cr[:,:-1])/2
        return dr,np.sqrt(dr**2+tu**2),du,np.sqrt(du**2+tr**2)
    def mat(s,mr,mu):
        wr=s.gr*mr; w=np.append(wr[:-1].ravel(),(s.gu*mu).ravel()); a,b=s.a,s.b
        return sp.csc_matrix((np.concatenate([w,w,-w,-w,2*wr[-1]]),(np.concatenate([a,b,a,b,s.last]),np.concatenate([a,b,b,a,s.last])))) 
    def newton(s,M):
        if s.lu is None: s.lu=sl.splu(s.mat(np.ones((s.nr,s.nu)),np.ones((s.nr,s.nu-1))))
        return s.lu.solve(-2*G4*M.ravel()).reshape(s.nr,s.nu)                # M: mass in the upper half-shell cell; 4 pi G M/(2 pi)
    def aqual(s,M,a0,P,tol=1e-7):
        b=-2*G4*M.ravel(); nb=np.abs(b).sum()
        def res(P): d,g,e,f=s.fields(P); return (d,g,e,f),s.mat(g/(g+a0)+1e-12,f/(f+a0)+1e-12)@P.ravel()-b
        F,r=res(P)
        for it in range(200):
            n=np.abs(r).sum()/nb
            if n<tol: break
            d,g,e,f=F; J=lambda n_,t:t/(t+a0)+1e-12+a0/(t+a0)**2*n_**2/np.maximum(t,1e-30)
            dP=sl.splu(s.mat(J(d,g),J(e,f))).solve(-r).reshape(P.shape); st=1.
            while True:
                F2,r2=res(P+st*dP)
                if np.abs(r2).sum()/nb<n or st<.05: break
                st/=2
            P=P+st*dP; F,r=F2,r2
        return P,np.abs(r).sum()/nb
    def plane(s,P,R):
        """pull at u = 0 from the first two rows (even in u), and pull averaged over the sphere"""
        u=s.uc; w=u[0]**2/(u[1]**2-u[0]**2); p=P[:,0]-w*(P[:,1]-P[:,0]); g=np.diff(p)/s.dx/s.rf[1:-1]; m=(np.diff(P,axis=0)*s.du).sum(1)/s.dx/s.rf[1:-1]
        return np.interp(np.log(R),s.xf[1:-1],g),np.interp(np.log(R),s.xf[1:-1],m)
def cells(s,f,prof,n=6):
    x,w=np.polynomial.legendre.leggauss(n); x,w=(x+1)/2,w/2
    r=np.exp(s.xf[:-1,None]+x*s.dx)[:,None,:,None]; u=(s.uf[:-1,None]+x*s.du[:,None])[None,:,None,:]; q=r*np.sqrt(1-u*u); z=r*u
    return (f(q)*prof(z)*2*np.pi*r**3*w[:,None]*w).sum((2,3))*s.dx*s.du
def model(g,gr,S,nr=150,nu_=44):
    R=g["R"]; s=Solve(.03*R[0],300*R[-1],nr,nu_); zd=.196*g["Rd"]**.633; zg=.3
    Md=cells(s,stars(g),lambda z:np.exp(-z/zd)/2/zd); Mg=cells(s,lambda q:np.interp(q,gr.r,S,right=0),lambda z:1/(2*zg*np.cosh(np.minimum(z/zg,60))**2))
    Mb=np.diff(bulge(g)(s.rf))[:,None]*s.du/2
    return s,Md,Mg,Mb
def field(j):
    g,full=j; f=os.path.join(H,"fields",g["nm"]+".npz")
    if os.path.exists(f): return g["nm"]
    gr,S,_=Q.invert(g); s,Md,Mg,Mb=model(g,gr,S); T=np.full((5,5,len(g["R"])),np.nan); E=T.copy(); P=None; rm=0
    for i,m in enumerate(ML):
        M=Mg+m*Md+1.4*m*Mb; PN=s.newton(M); gN,gs=s.plane(PN,g["R"])
        for k,a in enumerate(AT):
            a0=a*U
            if P is None: P=PN*3
            P,r=s.aqual(M,a0,P); rm=max(rm,r); gp,mean=s.plane(P,g["R"]); ok=(gN>0)&(gp>0)
            T[i,k]=np.where(ok,np.log10(np.where(ok,gp,1)/np.where(ok,nu(np.maximum(gN,1e-9)/a0)*gN,1)),np.nan); E[i,k]=np.log(mean/(nu(gs/a0)*gs))
    np.savez_compressed(f,T=T,E=E,res=rm); return g["nm"]
def test():
    """round mass: exact law; Kuzmin-like thin disc: quasi-linear closed form is not used, only Newton; grid doubling"""
    s=Solve(.01,3000); R=np.array([.5,1,3,10,30.]); a=1.*U; c=lambda q:1e10*q**3/(q*q+1)**1.5
    M=np.diff(c(s.rf))[:,None]*s.du/2; P,r=s.aqual(M,a,s.newton(M)); gp,_=s.plane(P,R); gn=G4*c(R)/R**2; print("Plummer ball: pull / exact law",np.round(gp/(nu(gn/a)*gn),4),"residual %.0e"%r)
    M=cells(s,lambda q:1e10*3/(2*np.pi)/(q*q+9)**1.5,lambda z:np.exp(-z/.05)/.1); gp,_=s.plane(s.newton(M),R); print("Kuzmin disc (b=3, thickness .05): Newton / closed form",np.round(gp/(G4*1e10*R/(R*R+9)**1.5),4))
if __name__=="__main__":
    from multiprocessing import Pool
    if sys.argv[1]=="test": test()
    if sys.argv[1]=="mass":
        o={}
        already={l.split("\t")[0] for l in open(os.path.join(K.L,"D1_data_red_team","DRIFT_TABLE.tsv")) if l.split("\t")[2] in ("yes","probable")}
        for g in load(tuple("ABX")):
            t=Q.gas_terms(g); gr,S,_=Q.invert(g); m=enclosed(g,gr,S,Q.layer(g,gr,S))
            o[g["nm"]+"|d"]=t["d"]; o[g["nm"]+"|s2"]=t["s2"]*(g["nm"] not in already); o[g["nm"]+"|m"]=m; o[g["nm"]+"|b"]=bulge(g)(g["R"])
        np.savez(os.path.join(H,"r1_mass.npz"),**o); print("galaxies",len(o)//4,"already corrected",len(already))
    if sys.argv[1]=="field":
        os.makedirs(os.path.join(H,"fields"),exist_ok=True); L=[(g,1) for g in load(tuple(sys.argv[2]))]
        with Pool(3) as p:
            for n in p.imap_unordered(field,L): pass
        print("fields done",len(L))
