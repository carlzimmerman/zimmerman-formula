from common import *
from scipy.spatial import cKDTree
import sys
A=.842842; h=.7; OMS=.307; HZ=70*np.sqrt(OMS/A**3+1-OMS)       # km/s per physical Mpc, H0 = 70 units
U=A/h; L=250*U; DEP=1500/HZ; print('box',L,'depth Mpc',DEP)
g=np.load('sim_gal.npz'); osm=g['osm']; k=osm>10**8.9; G_={n:g[n][k] for n in ('cen','orph','pos','m','v','r','osm','sm','id','upid')}; del g
pos=np.mod(G_['pos'][:,:3].astype('f8'),250)*U; vel=G_['pos'][:,3:].astype('f8'); lo=np.log10(G_['osm']); print('galaxies',len(lo),'orphans',G_['orph'].sum())
hi=np.flatnonzero(lo>10.25); print('host pool',len(hi),'n(>10.25)',len(hi)/(L/A)**3)
# NFW with own mass and concentration; three edges
def cinv(rat):  # Vmax^2/Vvir^2 -> c
    c=np.geomspace(2.163,80,2000); y=.21621656*c/(np.log(1+c)-c/(1+c)); return np.interp(rat,y,c)
m=G_['m'][hi]/h; rv=G_['r'][hi]*U/1e3; vv=np.sqrt(G*m/rv); c=np.clip(cinv((G_['v'][hi]/vv)**2),2.163,50)
print('c median for m 1e12, 1e13:',np.median(c[np.abs(np.log10(m)-12)<.1]),np.median(c[np.abs(np.log10(m)-13)<.1]))
cg=np.geomspace(2.1,51,45); X=np.geomspace(1e-3,300,900); 
def table(kind):
    T=np.zeros((len(cg),len(X)))
    for i,cc in enumerate(cg):
        def rho(x):
            y=1/(x*(1+x)**2)
            if kind=='bmo': t=2.6*cc; y=y*(t*t/(x*x+t*t))**2
            if kind=='cut': y=np.where(x<cc,y,0)
            return y
        x3=np.geomspace(1e-6,cc,4000); f=rho(np.minimum(x3,cc*(1-1e-12)))*4*np.pi*x3**3; M3=np.trapz(f,np.log(x3))+2*np.pi*x3[0]**2
        t=np.linspace(0,1,1500)**2                       # l = up to 400
        S=np.zeros(len(X))
        lm=np.sqrt(np.maximum(cc**2-X**2,0)) if kind=='cut' else np.full(len(X),3000.)
        for a in range(len(X)):
            if lm[a]<=0: continue
            s=np.arcsinh(lm[a]/X[a])*np.linspace(0,1,1500); l=X[a]*np.sinh(s); y=rho(np.sqrt(X[a]**2+l*l)*(1-1e-13)); S[a]=2*np.trapz(y*np.sqrt(X[a]**2+l*l),s)
        lx=np.log(X); f=2*np.pi*X*X*S; M2=np.r_[0,np.cumsum(.5*(f[1:]+f[:-1])*np.diff(lx))]+f[0]/2*(1.0)
        T[i]=(M2/(np.pi*X*X)-S)/M3
    return T
TB={k:table(k) for k in ('bmo','cut','nfw')}
def nfw_ring(kind,mm,rv,c,rings=RING,n=6):
    rs=rv/c; fi=np.interp(np.log(c),np.log(cg),np.arange(len(cg))); i=np.minimum(fi.astype(int),len(cg)-2); f=fi-i; out=np.zeros((len(mm),len(rings)-1),'f4'); lx0,dl=np.log(X[0]),np.log(X[1]/X[0]); T=TB[kind]
    for b in range(len(rings)-1):
        e=np.sqrt(np.linspace(rings[b]**2,rings[b+1]**2,2*n+1)[1::2]); s=0
        for R in e: y=(np.log(R/rs)-lx0)/dl; j=np.clip(y.astype(int),0,len(X)-2); w=y-j; s=s+(1-f)*((1-w)*T[i,j]+w*T[i,j+1])+f*((1-w)*T[i+1,j]+w*T[i+1,j+1])
        out[:,b]=s/n*mm/rs**2/1e12
    return out                                              # Msun/pc2
# check against the analytic NFW
def ana(x):
    a=np.where(x<1,np.arccosh(1/np.minimum(x,1-1e-12))/np.sqrt(np.maximum(1-x*x,1e-12)),np.arccos(1/np.maximum(x,1+1e-12))/np.sqrt(np.maximum(x*x-1,1e-12))); S=2/(x*x-1)*(1-a); return 4*(np.log(x/2)+a)/x**2-S
xx=np.array([.05,.3,.7,1.5,4]); i=20; mu=np.log(1+cg[i])-cg[i]/(1+cg[i]); print('table over analytic NFW',(np.interp(np.log(xx),np.log(X),TB['nfw'][i])*4*np.pi*mu/ana(xx)).round(4))
S={k:nfw_ring(k,m,rv,c) for k in TB}
np.savez('simb_host.npz',hi=hi,lo=lo[hi],cen=G_['cen'][hi],orph=G_['orph'][hi],lm=np.log10(m),c=c,pos=pos[hi],Mh=m,**{'S_'+k:v for k,v in S.items()}); np.savez('simb_gal.npz',lo=lo.astype('f4'),orph=G_['orph'],cen=G_['cen'],lsm=np.log10(G_['sm']).astype('f4'))
# pairs of galaxies, three lines of sight
for ax in range(3):
    o=[(ax+1)%3,(ax+2)%3]; s=np.mod(pos[:,ax]+vel[:,ax]/HZ,L); Y=np.c_[pos[:,o],s/DEP]; bx=np.array([L,L,L/DEP]); Y=np.minimum(np.mod(Y,bx),bx*(1-1e-12)); T=cKDTree(Y,boxsize=bx); I=[];J=[];RR=[]
    for a in range(0,len(hi),5000):
        q=T.query_ball_point(Y[hi[a:a+5000]],np.sqrt(2)); i=np.repeat(np.arange(a,min(a+5000,len(hi))),[len(x) for x in q]); j=np.concatenate([np.array(x,int) for x in q]); d=Y[j]-Y[hi[i]]; d-=bx*np.round(d/bx); R=np.hypot(d[:,0],d[:,1]); k=(R<1)&(np.abs(d[:,2])<1)&(j!=hi[i]); I.append(i[k].astype('i4'));J.append(j[k].astype('i4'));RR.append(R[k].astype('f4'))
    np.savez(f'simb_pair{ax}.npz',I=np.concatenate(I),J=np.concatenate(J),R=np.concatenate(RR)); print('axis',ax,'pairs',sum(map(len,I)),flush=True); del T,Y,I,J,RR
# neighbouring halos: mass inside 1 Mpc in projection, own halo left out
H=np.load('sim_hal.npz'); k=H['m']>3e10; hp=np.mod(H['pos'][k].astype('f8'),250)*U; hm=H['m'][k]/h; hr=H['r'][k]*U/1e3; hv=H['v'][k]; hid=H['id'][k]; del H
hc=np.clip(cinv(hv**2/(G*hm/hr)),2.163,50); rng=np.random.default_rng(5); big=np.flatnonzero(hm>1.2e12); NP=48; print('halos',len(hm),'big',len(big))
xg=np.linspace(0,1,400); own=np.r_[np.arange(len(hm))[hm<=1.2e12],np.repeat(big,NP)]; pp=[hp[hm<=1.2e12]]
cb=np.repeat(hc[big],NP); uu=rng.random(len(cb))*(np.log(1+cb)-cb/(1+cb)); lo_,hi_=np.zeros(len(cb)),cb.copy()
for _ in range(40): mid=.5*(lo_+hi_); t=np.log(1+mid)-mid/(1+mid)<uu; lo_[t]=mid[t]; hi_[~t]=mid[~t]
mu=rng.uniform(-1,1,len(cb)); ph=rng.uniform(0,2*np.pi,len(cb)); rr=mid*np.repeat(hr[big]/hc[big],NP); st=np.sqrt(1-mu*mu); pp.append(np.repeat(hp[big],NP,0)+np.c_[rr*st*np.cos(ph),rr*st*np.sin(ph),rr*mu]); pp=np.mod(np.concatenate(pp),L); mp=hm[own]/np.where(hm[own]>1.2e12,NP,1); oid=hid[own]
gid=G_['id'][hi]; D2=20*U; NB=np.zeros((len(hi),len(RING)-1),'f4'); edges=np.r_[0,RING]; ar=np.pi*np.diff(RING**2)
for ax in range(3):
    o=[(ax+1)%3,(ax+2)%3]; bx=np.array([L,L,L/D2]); Y=np.minimum(np.c_[pp[:,o],pp[:,ax]/D2],bx*(1-1e-12)); T=cKDTree(Y,boxsize=bx); Q=np.c_[pos[hi][:,o],pos[hi][:,ax]/D2]; Q=np.minimum(np.mod(Q,bx),bx*(1-1e-12))
    for a in range(0,len(hi),2500):
        q=T.query_ball_point(Q[a:a+2500],np.sqrt(2)); i=np.repeat(np.arange(a,min(a+2500,len(hi))),[len(x) for x in q]); j=np.concatenate([np.array(x,int) for x in q]); d=Y[j]-Q[i]; d-=bx*np.round(d/bx); R=np.hypot(d[:,0],d[:,1]); k=(R<1)&(np.abs(d[:,2])<1)&(oid[j]!=gid[i]); i,j,R=i[k],j[k],R[k]
        b=np.digitize(R,edges)-1; n=min(a+2500,len(hi))-a; Mr=np.bincount((i-a)*len(RING)+b,weights=mp[j],minlength=n*len(RING)).reshape(n,len(RING)); cum=np.cumsum(Mr,1)[:,:-1]; sh=Mr[:,1:]
        # mean over ring of Sigma_bar(<R) - Sigma(R): inner mass gives M/(pi R^2), mass in the ring counted at the ring's middle
        Rm=np.sqrt(.5*(RING[1:]**2+RING[:-1]**2)); f=2*np.log(RING[1:]/RING[:-1])/ar
        f2=(2*np.log(RING[1:]/Rm))/ar; NB[a:a+n]+=((cum*f+sh*f2-sh/ar)/1e12/3).astype('f4')
    print('neighbour mass axis',ax,flush=True); del T,Y
np.save('simb_nb.npy',NB)
