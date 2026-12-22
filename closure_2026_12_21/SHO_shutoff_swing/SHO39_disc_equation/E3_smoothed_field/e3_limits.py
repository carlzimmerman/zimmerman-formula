"""the price of one universal length: extra pull kept in small round systems, kernel applied on both sides (Helmholtz H, Gaussian G). python e3_limits.py
Masses and radii only, no speeds: classical dwarfs (McConnachie table of the record) and set-A discs treated as round."""
import os,csv,sys; import e3_core as E, numpy as np, s39_vars as W; from math import sqrt,pi; from scipy.special import erf
F=W.F; Gn=4.30091e-6; A={"canonical":.93603e-10*F.KPC,"alt":1.1312e-10*F.KPC}; ROOT=os.path.join(E.LANE,"..","..","..")
def enc(r,a,l,k):
    """part of a smoothed thin shell of radius a inside r"""
    r=r[:,None]; a=a[None]
    if k=="H":
        x,y=np.minimum(r,a),np.maximum(r,a); e1,e2=np.exp(-(y-x)/l),np.exp(-(y+x)/l); return np.where(r<=a,((r-l)*e1+(r+l)*e2)/2/a,1-(r+l)/2/a*(e1-np.exp(-(r+a)/l)))
    s=sqrt(2)*l; return .5*(erf((r-a)/s)+erf((r+a)/s))-l/(a*sqrt(2*pi))*(np.exp(-(r-a)**2/s**2)-np.exp(-(r+a)**2/s**2))
nu=lambda y:.5+np.sqrt(.25+1/np.maximum(y,1e-300))
def kept(x,m,a0,l,k):
    am=np.sqrt(x[1:]*x[:-1]); w=enc(x,am,l,k); w0=enc(x,x[:1]*.5,l,k)[:,0]; mk=m[0]*w0+w@np.diff(m); y=lambda q:Gn*q/x**2/a0; p0=(nu(y(m))-1)*m; p=(nu(y(mk))-1)*mk; return p[0]*w0+w@np.diff(p),p0
DW=[]
for d in csv.DictReader(open(os.path.join(ROOT,"real_research","data","dsph","mcconnachie2012_dsph.csv"))):
    if not d["e_sigma*"] or float(d["VMag"])>-8 or d["Name"].startswith(("M32","NGC","Sagittarius")): continue
    DW.append((d["Name"],float(d["R2"])/1e3,2*10**(-.4*(float(d["VMag"])-4.83))+1.33e6*float(d["M.HI"] or 0)))
if __name__=="__main__":
    print(len(DW),"dwarfs, half-light radius (kpc) from",min(d[1] for d in DW),"to",max(d[1] for d in DW)); LG=[.007,.02,.03,.05,.07,.1,.15,.2,.3,.5,1.,3.]
    for f,a0 in A.items():
        for k in "HG":
            print(f"[{f}] kernel {k}: l (kpc) | part of the extra pull kept at the half-light radius: smallest, median | Pal 4 size 18 pc, 2e4 Msun | set-A discs as round systems: rms change of log g, dex | at a point mass 1e10 Msun, r = 30 kpc")
            for l in LG:
                o=[]
                for n,r,M in DW: x=np.geomspace(min(r,l)/60,max(r,l)*60,300); p,p0=kept(x,M*x**3/(x*x+r*r/.5874)**1.5,a0,l,k); o.append(np.interp(r,x,p/p0))
                r=.018; x=np.geomspace(min(r,l)/60,max(r,l)*60,300); p,p0=kept(x,2e4*x**3/(x*x+r*r/.5874)**1.5,a0,l,k); pal=np.interp(r,x,p/p0); d=[]
                for n in F.names("A"):
                    q=F.NM[n]; B=q["g"]+q["d"]+q["b"]; w_=(B>0)&F.C.used(q); R=q["R"][w_]; g=B[w_]/R; x=np.geomspace(min(R[0],l)/30,max(R[-1],l)*30,260); gm=np.where(x<R[0],g[0]*x/R[0],np.where(x>R[-1],g[-1]*(R[-1]/x)**2,np.exp(np.interp(np.log(x),np.log(R),np.log(g)))))*x*x/Gn; m=np.maximum.accumulate(gm); p,p0=kept(x,m,a0,l,k); d+=list(np.interp(R,x,np.log10((m+p)/(m+p0))))
                x=np.geomspace(l/100,3e3,400); p,p0=kept(x,np.full(400,1e10),a0,l,k); print(f"   {l:6.3f} | {min(o):.2f} {np.median(o):.2f} | {pal:.2f} | {np.sqrt(np.mean(np.square(d))):.4f} | {np.interp(30,x,p/p0):.3f}")
