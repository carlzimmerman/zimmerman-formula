"""SHO41 step 3: pulls of each galaxy's model in the plane, at 60 radii from 0.1 to 6 disc lengths. No speed is used.
Star mass: the infrared total at one solar mass per solar light, spread like the sharp z light times 10^(1.0 x (g-r)), each galaxy's own smoothed colour profile (Roediger & Courteau 2015: slopes 0.67 to 1.31 for the z and H bands).
Newton's pull of the stars, of the same stars weighted by their colour difference (for other slopes, total mass kept), of the gas; mass inside each sphere; the action's own field (mu = x/(1+x), solved with SHO23's solver) for 3 star scales x 4 values of a0.
python3 p41_field.py run OF K [VARIANT] | check        VARIANT: a name in VAR, kept in its own folder"""
import os,sys,pickle,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode=True; sys.path[:0]=[HERE,os.path.join(HERE,"..","SHO23_disc_field_kappa")]; import sho23_solver as S
XE=np.arange(1,61)/10.; UN=np.array([.32,.5,.8]); AN=np.array([.6,.9,1.35,2.025])*1e-10; FD=os.path.join(HERE,"cache","fields"); S0=1.; SAM=os.path.join(HERE,"cache","sample.pkl")
def ring(lHI):
    """HI surface density: Gaussian ring, peak at 0.39 and width 0.35 of the HI radius; total = the HI mass. Returns function of R (kpc) in Msun/pc^2, helium in (1.33)"""
    RH=10**(.506*lHI-3.293)/2; u=np.linspace(0,4,2001)*RH; f=lambda r:np.exp(-(r/RH-.39)**2/2/.35**2); n=2*np.pi*np.sum((f(u)*u)[1:]*np.diff(u))*1e6; return lambda r:1.33*10**lHI/n*f(r),RH
def colour(x,w=.25):
    """g-r at the isophotes of x["r"], smoothed over a quarter disc length; held inside 1.2 arcsec and beyond three disc lengths or where it gets noisy"""
    c=x["m_g"]-x["m_r"]; R=x["R"]; q=np.isfinite(c)&(R>1.2)&(R<3*x["Rd"])&(np.where(np.isfinite(x["m_g"]),x["m_g"],99)<26); u=np.linspace(R[q][0],R[q][-1],160); y=np.interp(u,R[q],c[q]); h=w*x["Rd"]; K=np.exp(-(u[:,None]-u[None])**2/2/h/h); g=K@y/K.sum(1); return np.interp(R,u,g)
def stars(x,slope=S0,flat=None):
    """face-on star surface density (Msun/pc^2 at mass-to-light 1, total = infrared light) and its derivative with the slope; flat: SPARC's rule instead, a fall of that many dex per disc length"""
    r,I=x["r"],np.maximum(x["I"],1e-9); g=colour(x) if flat is None else -flat*np.clip(x["R"]/x["Rd"]-1,-1,2); A=lambda f:np.sum(((f*r)[1:]+(f*r)[:-1])/2*np.diff(r)); k=slope if flat is None else 1.; b=I*10**(k*(g-g[len(g)//2])); b*=A(I)/A(b); return b,b*np.log(10)*(g-A(b*g)/A(b))
class Model:
    def __init__(s,x,slope=S0,flat=None,zs=1.,zg=.3,nr=160,nt=48,lHI=None,sphere=0.,rgas=1.):
        rd=s.rd=x["rd"]; g=s.g=S.Grid(.01*rd,600*rd,nr,nt); s.R=XE*rd; zd=zs*.196*rd**.633; r=x["r"]; b,d=stars(x,slope,flat); lr=r[-1]; lI=np.log(b); pt=d/b
        base=lambda q:np.exp(np.where(q<=lr,np.interp(q,r,lI),lI[-1]-(q-lr)/rd))*1e6; pat=lambda q:np.interp(q,r,pt)
        thin=lambda q,z,h:np.exp(-z/h)/(2*h)*(q<lr+8*rd)
        if sphere:
            u=np.linspace(.8*rd,3.5*rd,100); sl,b0=np.polyfit(u,np.interp(u,r,lI),1); disc=lambda q:np.where(q<1.5*rd,np.minimum(np.exp(b0+sl*q)*1e6,base(q)),base(q)); ex=lambda q:base(q)-disc(q); e=np.linspace(0,1.5*rd,400); m=np.concatenate([[0],np.cumsum(2*np.pi*(ex(e)*e)[1:]*np.diff(e))]); d=np.diff(m)/(4/3*np.pi*np.diff(e**3)); d=np.append(d,[0]); s.Mb=g.mass(lambda q,z:d[np.minimum(np.searchsorted(e,np.sqrt(q*q+z*z),side="right")-1,len(d)-1)]); s.Ms=g.mass(lambda q,z:disc(q)*thin(q,z,zd))+sphere*s.Mb
        else: s.Ms=g.mass(lambda q,z:base(q)*thin(q,z,zd))
        s.Mt=g.mass(lambda q,z:base(q)*pat(q)*thin(q,z,zd)); f,s.RH=ring(x["lHI"] if lHI is None else lHI); s.Mg=g.mass(lambda q,z:f(q/rgas)/rgas**2*1e6/(2*zg*np.cosh(np.clip(z/zg,0,60))**2)*(q<4*s.RH*rgas))
        s.g3=[g.gplane(g.newton(m),s.R) for m in (s.Ms,s.Mt,s.Mg)]; s.m3=[np.interp(s.R,g.rf,np.concatenate([[0],2*m.sum(1).cumsum()])) for m in (s.Ms,s.Mt,s.Mg)]
    def act(s,U=UN,A=AN):
        T=np.empty((len(U),len(A),len(s.R))); res=0
        for i,u in enumerate(U):
            P=None; gN=s.g3[2]+u*s.g3[0]
            for j,a in enumerate(A):
                P,r,_=s.g.aqual(s.Mg+u*s.Ms,a/S.ACC,P=P); res=max(res,r); gx=s.g.gplane(P,s.R); k=(gx>0)&(gN>0); T[i,j]=np.where(k,np.log(np.where(k,gx,1)/np.where(k,S.nu_s(np.maximum(gN,1e-9)/(a/S.ACC))*gN,1)),np.nan)
        return T,res
VAR=dict(ball=dict(sphere=1.),sphere=dict(sphere=1.4),flat03=dict(flat=.03),thick=dict(zs=1.6),gaswide=dict(rgas=1.35),gastight=dict(rgas=.75))       # central light as a ball; the same with 1.4 times the mass-to-light ratio; SPARC's gradient; thicker stars; wider and tighter gas ring
def path(n,v=None): return os.path.join(FD+("_"+v if v else ""),n.replace("/","_")+".npz")
def make(x,v=None):
    f=path(x["n"],v)
    if os.path.exists(f): return 0.
    m=Model(x,**(VAR[v] if v else {})); T,res=m.act(); t=f+f".{os.getpid()}.npz"; np.savez(t,gs=m.g3[0],gt=m.g3[1],gg=m.g3[2],ms=m.m3[0],mt=m.m3[1],mg=m.m3[2],T=T,res=res,RH=m.RH,rd=m.rd); os.replace(t,f); return res
if __name__=="__main__":
    v=sys.argv[4] if len(sys.argv)>4 else None; os.makedirs(FD+("_"+v if v else ""),exist_ok=True); Y=pickle.load(open(SAM,"rb")); t0=time.time()
    if sys.argv[1]=="run":
        of,k=int(sys.argv[2]),int(sys.argv[3]); w=0
        for i,x in enumerate(Y[k::of]):
            w=max(w,make(x,v))
            if i%20==0: print(k,i,len(Y[k::of]),f"{time.time()-t0:.0f} s, worst leftover {w:.1e}",flush=True)
        print("done",k,f"{time.time()-t0:.0f} s, worst leftover {w:.1e}")
    else:
        for x in Y[:200:67]:
            t=time.time(); m=Model(x); T,res=m.act(); t1=time.time()-t; q=Model(x,nr=320,nt=96); F,_=q.act([.5],[.9e-10]); k=[2,6,9,14,19,29,39]
            print(x["n"],f"{t1:.1f} s leftover {res:.1e} | R/Rd",XE[k],"| ln(action/round)",T[1,1][k].round(3),"| finer grid",F[0,0][k].round(3),"| gN/a0",((m.g3[2]+.5*m.g3[0])*S.ACC/.9e-10)[k].round(2),"| gas share",(m.g3[2]/(m.g3[2]+.5*m.g3[0]))[k].round(2),"HI radius",round(m.RH/m.rd,1))
