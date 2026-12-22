import numpy as np,os,warnings
warnings.simplefilter('ignore')
from cam import fold,lum,kTg,Pin
from count import dL,dA
B='SCRATCH/blind_x/'
G=6.6743e-11;Ms=1.98847e30;kpc=3.0856776e19;mp=1.672622e-27;keV=1.602177e-16;MU=.6
MG=np.linspace(10.9,11.3,5); ZG=np.linspace(.1,.5,17); FG=np.geomspace(.02,300,73); RG4=np.array([250,500,1000,2000.])
CFG={'R250 Z.3':(250,'beta',.3),'R250 Z.1':(250,'beta',.1),'R700 Z.3':(700,'beta',.3),'even250 Z.1':(250,'even',.1)}
def structure(M,f,comp,a0,Rg,shape,n=1500):
    # M: solar; f scalar: returns shell radii kpc, volume m3, rho kg/m3, kT keV
    x=np.geomspace(.05,Rg,n+1); r=np.sqrt(x[1:]*x[:-1]); V=4/3*np.pi*np.diff(x**3)
    s=(1+(r/10)**2)**(-1.5*.37) if shape=='beta' else np.ones(n)
    m=np.cumsum(s*V); m0=np.interp(250,x[1:],m) if Rg>250 else m[-1]
    rho=s*f*M*Ms/(m0*kpc**3); mg=f*M*(m-.5*s*V)/m0
    mc=comp*M*np.minimum(r/250,1); gN=G*Ms*(M+mg+mc)/(r*kpc)**2
    g=.5*(gN+np.sqrt(gN**2+4*a0*gN)); dr=np.diff(x)*kpc
    q=rho*g*dr; P=np.cumsum(q[::-1])[::-1]-.5*q
    return r,V*kpc**3,rho,P*MU*mp/rho/keV
_W={}
def Wtab(r,Rg):
    # fraction of light of the shell at r that lands inside projected 250,500,1000,2000 kpc, beam included -> [4,z,r]
    k=(Rg,len(r))
    if k in _W: return _W[k]
    c,w=np.polynomial.legendre.leggauss(24); c=.5*(c+1);w=.5*w
    out=np.empty((4,len(ZG),len(r)))
    for j,z in enumerate(ZG):
        s=8.66/206264.806*dA(z)*1e3 # beam scale in kpc
        b=np.concatenate([[0],np.geomspace(.05,Rg,500)])
        for q,Ra in enumerate(RG4):
            P=Pin(b,Ra,s,1500); out[q,j]=(np.interp(r[:,None]*np.sqrt(1-c*c),b,P)*w).sum(1)
    _W[k]=out; return out
NHX=1.40 # rho = 1.40 m_p n_H ; n_e = 1.20 n_H
def table(cfg,comp,a0):
    Rg,sh,Zm=CFG[cfg]; F=np.log(np.maximum(fold(ZG,Zm),1e-60)); Lb=np.log(np.maximum(lum(Zm),1e-60)); lk=np.log(kTg)
    geo=(1+ZG)/(4*np.pi*(dL(ZG)*3.0856776e24)**2)
    T=np.empty((4,len(MG),len(ZG),len(FG)));L=np.empty((len(MG),len(FG)));KT=np.empty_like(L)
    for i,lm in enumerate(MG):
        for k,f in enumerate(FG):
            r,V,rho,kT=structure(10**lm,f,comp,a0,Rg,sh); W=Wtab(r,Rg)
            nH=rho/(NHX*mp)*1e-6; em=1.2*nH**2*V*1e6; lt=np.log(np.clip(kT,kTg[0],kTg[-1]))
            u=np.clip(np.searchsorted(lk,lt)-1,0,len(lk)-2); a=(lt-lk[u])/(lk[u+1]-lk[u])
            Lam=np.exp(F[u]*(1-a)[:,None]+F[u+1]*a[:,None]) # [r,z]
            T[:,i,:,k]=np.einsum('qjr,rj,r->qj',W,Lam,em)*geo
            l=np.exp(Lb[u]*(1-a)+Lb[u+1]*a)*em; L[i,k]=l.sum(); KT[i,k]=(l*kT).sum()/l.sum()
    return T,L,KT
def get(cfg,comp,a0):
    fn=B+'tab/%s_%g_%g.npz'%(cfg.replace(' ','_'),comp,a0*1e10); os.makedirs(B+'tab',exist_ok=True)
    if not os.path.exists(fn):
        T,L,K=table(cfg,comp,a0); np.savez(fn,T=T,L=L,K=K)
    d=np.load(fn); return d['T'],d['L'],d['K']
def rates(T,m,z):
    # interpolate log rate to each galaxy -> [gal, f]
    a=np.clip((m-MG[0])/(MG[1]-MG[0]),0,len(MG)-1.000001);i=a.astype(int);a=(a-i)[:,None]
    b=np.clip((z-ZG[0])/(ZG[1]-ZG[0]),0,len(ZG)-1.000001);j=b.astype(int);b=(b-j)[:,None]
    l=np.log(np.maximum(T,1e-300)); return np.exp((1-a)*(1-b)*l[i,j]+a*(1-b)*l[i+1,j]+(1-a)*b*l[i,j+1]+a*b*l[i+1,j+1])
def solve(P,X): # P: predicted sum on FG grid, X target
    if not X>0: return 0.
    if X<P[0]: return float(FG[0]*np.sqrt(X/P[0]))
    if X>P[-1]: return np.inf
    return float(np.exp(np.interp(np.log(X),np.log(P),np.log(FG))))
if __name__=='__main__':
    import time
    from multiprocessing import Pool
    t=time.time(); jobs=[(c,k,a) for a in(9.3603e-11,1.1312e-10) for k in(.89,0.) for c in CFG]
    with Pool(4) as p: o=p.starmap(get,jobs,chunksize=1)
    print('time',time.time()-t)
    for j,(T,L,K) in zip(jobs,o):
        mono=(np.diff(T[0],axis=-1)>0).all()
        q=[np.argmin(abs(FG-f)) for f in(1,2,4,6,10)]
        print(j,'mono',mono,'M=11.1: f',np.round(FG[q],2),'counts in 135 s z=.3',np.round(T[0,2,8,q]*135,4),'L0.5-2 [1e41]',np.round(L[2,q]/1e41,3),'Lw kT',np.round(K[2,q],3))
    r,V,rho,kT=structure(10**11.05,6.05,.89,9.3603e-11,250,'beta')
    print('kT(r) f=6.05 crowded',[(x,round(float(np.interp(x,r,kT)),3)) for x in(1,3,10,30,60,100,150,200,240)],'n_H(10kpc)',np.interp(10,r,rho)/(1.4*mp)*1e-6)
