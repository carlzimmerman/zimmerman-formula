# counts and exposure*area in rings for galaxies and two sets of random empties
import numpy as np,warnings,sys,time
warnings.simplefilter('ignore')
from multiprocessing import Pool
from scipy.spatial import cKDTree
from scipy.integrate import quad
from sel import tile,B
PIX=4.0 # arcsec
EDG=np.array([125,250,500,1000,2000.])
_z=np.linspace(0,1.2,2401); _c=np.concatenate([[0],np.cumsum(.5*(1/np.sqrt(.3*(1+_z[1:])**3+.7)+1/np.sqrt(.3*(1+_z[:-1])**3+.7))*np.diff(_z))])*299792.458/70
def dA(z): return np.interp(z,_z,_c)/(1+z)      # Mpc, proper
def dL(z): return np.interp(z,_z,_c)*(1+z)
def rpix(z): return 1/(dA(z)*1e3)*206264.806/PIX  # pixels per kpc
names=np.load(B+'tiles.npz')['names']
def sun(n,a,b): # n equal-area points in a ring a..b
    k=np.arange(n)+.5; r=np.sqrt(a*a+(b*b-a*a)*k/n); p=k*np.pi*(3-np.sqrt(5)); return r*np.cos(p),r*np.sin(p)
RIN=np.concatenate([[0],EDG[:-1]]); NP=[24,32,48,80,120]; PTS=[sun(n,a,b) for n,a,b in zip(NP,RIN,EDG)]
def one(a):
    tt,x,y,z=a
    d=np.load(B+'cache/'+str(names[tt])+'.npz'); tr=cKDTree(np.c_[d['x'],d['y']]); e=d['e']
    s=rpix(z); C=np.empty((len(x),5),np.int32); E=np.empty((len(x),5),np.float32); p=np.c_[x,y]
    for j in range(5):
        C[:,j]=tr.query_ball_point(p,s*EDG[j],return_length=True)
        px,py=PTS[j]; o=np.zeros(len(x))
        for u,v in zip(px,py):
            ix=np.floor((x+s*u+.5)/4).astype(int); iy=np.floor((y+s*v+.5)/4).astype(int)
            g=(ix>=0)&(ix<810)&(iy>=0)&(iy<810); o[g]+=e[iy[g],ix[g]]
        E[:,j]=o/len(px)*np.pi*(EDG[j]**2-RIN[j]**2)*(s*PIX/60)**2 # s * arcmin^2
    C[:,1:]=np.diff(C,axis=1); return C,E
def run(t,x,y,z,pool):
    o=np.argsort(t,kind='stable'); cut=np.flatnonzero(np.diff(t[o]))+1; gr=np.split(o,cut)
    jobs=[];ids=[]
    for g in gr:
        for k in range(0,len(g),20000): h=g[k:k+20000]; ids.append(h); jobs.append((int(t[h[0]]),x[h],y[h],z[h]))
    C=np.empty((len(t),5),np.int32);E=np.empty((len(t),5),np.float32)
    for h,(c,e) in zip(ids,pool.imap(one,jobs)): C[h]=c;E[h]=e
    return C,E
def cenexp(t,x,y,M):
    return M[t,np.clip(np.floor((y+.5)/4).astype(int),0,809),np.clip(np.floor((x+.5)/4).astype(int),0,809)]
NE=24;NC=48
def empties(ra,dec,M,seed):
    rg=np.random.default_rng(seed); n=len(ra); th=np.sqrt(rg.uniform(.25,4,(n,NC))); ph=rg.uniform(0,2*np.pi,(n,NC))
    th=np.radians(th); d0=np.radians(dec)[:,None]; r0=np.radians(ra)[:,None]
    de=np.arcsin(np.sin(d0)*np.cos(th)+np.cos(d0)*np.sin(th)*np.cos(ph))
    r=r0+np.arctan2(np.sin(ph)*np.sin(th)*np.cos(d0),np.cos(th)-np.sin(d0)*np.sin(de))
    a=np.degrees(r).ravel()%360; b=np.degrees(de).ravel(); t,x,y,c=tile(a,b)
    ok=(c>0)&(x>45)&(x<3194)&(y>45)&(y<3194); ok[ok]=cenexp(t[ok],x[ok],y[ok],M)[...]>=5
    ok=ok.reshape(n,NC); rk=np.cumsum(ok,1); use=ok&(rk<=NE); nn=use.sum(1)
    k=np.flatnonzero(use.ravel()); return k//NC,a[k],b[k],t[k],x[k],y[k],nn
if __name__=='__main__':
    t0=time.time(); g=dict(np.load(B+'gal.npz'))
    M=np.stack([np.load(B+'cache/'+str(n)+'.npz')['e'] for n in names])
    ce=cenexp(g['t'],g['x'],g['y'],M); k=ce>=5; print('galaxies on frame',len(k),'dropped for exposure < 5 s',(~k).sum())
    g={a:b[k] for a,b in g.items()}; g['ce']=ce[k]
    with Pool(4) as p:
        C,E=run(g['t'],g['x'],g['y'],g['z'],p); np.savez(B+'cnt_gal.npz',C=C,E=E,**g); print('gal done',time.time()-t0,flush=True)
        for s in (1,2):
            i,a,b,t,x,y,nn=empties(g['ra'],g['dec'],M,1000+s)
            print('set',s,'empties',len(i),'per galaxy min/median',nn.min(),np.median(nn),'galaxies with <20',(nn<20).sum(),time.time()-t0,flush=True)
            C,E=run(t,x,y,g['z'][i],p); np.savez(B+'cnt_e%d.npz'%s,C=C,E=E,i=i,ra=a,dec=b,t=t,x=x,y=y); print('done',time.time()-t0,flush=True)
