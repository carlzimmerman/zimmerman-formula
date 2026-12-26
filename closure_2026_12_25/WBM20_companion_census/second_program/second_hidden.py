"""WBM20, second program, part 2: companions of single stars of a pair, from the population of section 2 of the page, and what Gaia does with them.
Photocentre orbit sampled every two months over 66 months (34 for the older release); slope of a straight line = the motion Gaia states; what is left over = the excess of RUWE.
Commands: census | keep | nodes. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, time
for q in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'): os.environ[q]='1'
import numpy as np
np.seterr(all='ignore')   # this computer's matrix product warns without cause; the results are checked to be finite below
from scipy.special import expit
HERE=os.path.dirname(os.path.abspath(__file__)); DAT=os.path.normpath(os.path.join(HERE,'..','..','..','_external_data','wbm20','second'))
LOGP0,SIGP=5.06,1.35; QLO,QSL,FTW=0.1,-0.9,0.03; KM=4.740470463      # km/s for 1 au/yr
# absolute G magnitude against mass: medians of census.npz above 0.23 Msun, standard main-sequence values below
_mm=np.array([0.02,0.04,0.06,0.075,0.085,0.10,0.123,0.162,0.20,0.232,0.279,0.329,0.377,0.456,0.547,0.648,0.748,0.848,0.948,1.046,1.169,1.342,1.601,1.961,2.68,4.0])
_MG=np.array([24.,21.,19.,17.2,15.9,14.3,13.4,12.5,11.9,11.35,10.84,10.41,9.94,9.14,8.27,7.36,6.55,5.83,5.19,4.63,4.01,3.27,2.40,1.54,0.52,-0.5])
def MG_of(m): return np.interp(np.log(m),np.log(_mm),_MG)
def m_of(MG): return np.exp(np.interp(-MG,-_MG,np.log(_mm)))
def rate(m): return 0.295*(m/0.6)**0.21
SREF=4.6                                                                 # thousand au, middle of the census pairs: my choice
def sig_al(G): return np.interp(G,[6,12,13,14,15,16,17,18],[0.15,0.13,0.13,0.15,0.22,0.36,0.6,1.0])  # mas, one look
def draw_q(rng,n):
    p=1+QSL; q=(QLO**p+rng.random(n)*(1-QLO**p))**(1/p); t=rng.random(n)<FTW; q[t]=rng.uniform(0.95,1,t.sum()); return q
_qg=np.linspace(0.1,1,46); _mg=np.geomspace(0.05,4,60)
def _split():
    T=np.zeros((60,46))
    for i,M in enumerate(_mg):
        x=np.linspace(0.6,1,200)
        for j,q in enumerate(_qg):
            tot=-2.5*np.log10(10**(-0.4*MG_of(M*x))+10**(-0.4*MG_of(M*x*q))); T[i,j]=np.interp(-MG_of(M),-tot,x) if tot[-1]<MG_of(M) else 1.
    return T
_ST=_split()
def split(M,q):                                                          # true mass of the star / mass read from the joint light
    a=np.log(M/_mg[0])/np.log(_mg[1]/_mg[0]); b=(q-0.1)/0.02; i=np.clip(a.astype(int),0,58); j=np.clip(b.astype(int),0,44); a=np.clip(a-i,0,1); b=np.clip(b-j,0,1)
    return (1-a)*(1-b)*_ST[i,j]+a*(1-b)*_ST[i+1,j]+(1-a)*b*_ST[i,j+1]+a*b*_ST[i+1,j+1]
def kepler(Mn,e):
    Mn=np.mod(Mn+np.pi,2*np.pi)-np.pi; E=Mn+0.85*np.sign(Mn)*e
    for _ in range(7): E=E-(E-e*np.sin(E)-Mn)/(1-e*np.cos(E))
    return E
T4,T3,NT,N3=5.5,34/12.,33,17
tt=np.linspace(0,T4,NT)
def slope_w(t): z=t-t.mean(); return z/np.sum(z*z)
W4=slope_w(tt); W3=np.zeros(NT); W3[:N3]=slope_w(tt[:N3])
def p_seen(theta,dG): return expit((5.26+1.66*np.log2(np.maximum(theta,1e-4))-dG)/0.61)
def companions(rng,m,d,full=True):
    """one companion for each entry of m [Msun, from the light] and d [pc]"""
    n=len(m); q=draw_q(rng,n); f=split(m,q); m1=m*f; m2=q*m1; mt=m1+m2
    lp=rng.normal(LOGP0,SIGP,n); P=10**lp/365.25; a=(mt*P*P)**(1/3.)
    e=np.where(10**lp<12,0.,rng.uniform(0,0.9,n))
    MG=MG_of(m); G=MG+5*np.log10(d/10); dG=MG_of(m2)-MG_of(m1); l=10**(-0.4*dG); off=m2/mt-l/(1+l)
    ci=rng.uniform(-1,1,n); si=np.sqrt(1-ci*ci); w=rng.uniform(0,2*np.pi,n); O=rng.uniform(0,2*np.pi,n); M0=rng.uniform(0,2*np.pi,n)
    A=a*(np.cos(O)*np.cos(w)-np.sin(O)*np.sin(w)*ci); B=a*(np.sin(O)*np.cos(w)+np.cos(O)*np.sin(w)*ci)
    F=a*(-np.cos(O)*np.sin(w)-np.sin(O)*np.cos(w)*ci); H=a*(-np.sin(O)*np.sin(w)+np.cos(O)*np.cos(w)*ci)
    E=kepler(M0,e); be=np.sqrt(1-e*e); X=np.cos(E)-e; Y=be*np.sin(E); px,py=A*X+F*Y,B*X+H*Y
    th=np.hypot(px,py)/d
    out=dict(q=q,a=a,lp=lp,dm=mt-m,th=th,dG=dG,G=G,m2=m2)
    if not full: return out
    Ed=2*np.pi/P/(1-e*np.cos(E)); Xd,Yd=-np.sin(E)*Ed,be*np.cos(E)*Ed
    vx,vy=A*Xd+F*Yd,B*Xd+H*Yd; rms=np.zeros(n); cx=np.zeros(n); cy=np.zeros(n)
    sh=P<0.35; vx[sh]=vy[sh]=0
    if sh.any(): rms[sh]=np.sqrt(((A**2+B**2)*(0.5-0.25*e*e)+(F**2+H**2)*0.5*(1-e*e))[sh]/2)     # var X = 1/2 - e^2/4, var Y = (1-e^2)/2
    mid=np.where((P>=0.35)&(P<400))[0]
    for c in np.array_split(mid,max(1,len(mid)//100000)):
        E=kepler(M0[c,None]+2*np.pi*(tt[None]-T4/2)/P[c,None],e[c,None]); X=np.cos(E)-e[c,None]; Y=be[c,None]*np.sin(E)
        x=A[c,None]*X+F[c,None]*Y; y=B[c,None]*X+H[c,None]*Y
        vx[c]=x@W4; vy[c]=y@W4; cx[c]=x@W3-vx[c]; cy[c]=y@W3-vy[c]
        rx=x-x.mean(1)[:,None]-vx[c,None]*(tt-T4/2); ry=y-y.mean(1)[:,None]-vy[c,None]*(tt-T4/2); rms[c]=np.sqrt(((rx**2).mean(1)+(ry**2).mean(1))/2)
    assert np.isfinite(vx).all() and np.isfinite(vy).all() and np.isfinite(rms).all() and np.isfinite(cx).all()
    off=np.abs(off); uw=np.sqrt(1+(1e3*rms*off/d/sig_al(G))**2)
    out.update(kx=vx*off*KM,ky=vy*off*KM,cx=cx*off,cy=cy*off,ruwe=uw,
        left=(1-p_seen(th,dG))*(~((th>0.15)&(dG<4)))*(uw<1.4))
    return out
MN=np.geomspace(0.11,3.7,12); DN=np.array([8.,30.,60.,100.,150.,210.,280.,360.,450.,540.])
if __name__=='__main__':
    what=sys.argv[1]; t0=time.time(); rng=np.random.default_rng(20)
    if what=='census':
        c=np.load(os.path.join(DAT,'census.npz')); m,d,s,th,dG,G=(c[k].astype(float) for k in ('m','d','s','th_c','dG','G'))
        K=40; pred=[]
        for k in range(K):
            o=companions(rng,m,d,False); w=rate(m)*(s/SREF)**0.05*(o['a']<200*s)/K; g2=G+o['dG']
            pred.append(np.c_[o['th'],o['dG'],o['th']*d,g2,w*p_seen(o['th'],o['dG'])*expit((20.7-g2)/0.2),w*p_seen(o['th'],o['dG']),d,m,s,w].astype(np.float32))
        p=np.concatenate(pred); ob=np.isfinite(th)&(th*d<200*s*1.0); ob2=np.isfinite(th)
        print('stars %d; companions seen, all %d, under a fifth of the separation of the pair on the sky %d; the page fits 2261'%(len(m),ob2.sum(),ob.sum()))
        print('foretold: %.0f with a limit at G = 20.7, %.0f without; sum of all companions %.0f'%(p[:,4].sum(),p[:,5].sum(),p[:,9].sum()))
        chi=0; nb=0
        for nm,ip,o,ed in (('angle [arcsec]',0,th,[0,.2,.3,.5,.8,1.2,2,3,5,10,60]),('magnitudes fainter',1,dG,[0,.3,1,2,3,4,5,6,7,9,14]),('au on the sky',2,th*d,[0,50,100,150,200,300,500,1000,2000,6000]),('G of the companion',3,G+dG,[5,12,14,16,17,18,19,20,21,24]),('distance pc',6,d,[0,100,150,200,250,300,400,500]),('mass',7,m,[.2,.35,.5,.7,.9,1.1,1.4,3]),('separation of the pair, thousand au',8,s,[2,3,4,6,9,14,31])):
            O=np.histogram(o[ob],ed)[0]; Pn=np.histogram(p[:,ip],ed,weights=p[:,4])[0]; Pz=np.histogram(p[:,ip],ed,weights=p[:,5])[0]
            sc=O.sum()/Pn.sum(); ch=np.sum((O-sc*Pn)**2/np.maximum(sc*Pn,1)); print(nm); print('  edges   ',*['%7g'%z for z in ed]); print('  seen    ',*['%7d'%z for z in O]); print('  foretold',*['%7.0f'%z for z in Pn]); print('  no limit',*['%7.0f'%z for z in Pz]); print('  ratio   ',*['%7.2f'%z for z in O/np.maximum(Pn,.1)],'  shape chi2 %.0f / %d'%(ch,len(O)-1))
        w=p[:,9]; tot=w.sum(); print('t=%.0fs'%(time.time()-t0))
    if what=='keep':
        c=np.load(os.path.join(DAT,'changes.npz')); ch=c['chi']; ok=np.isfinite(ch)&np.isfinite(c['cov'][:,0,0]); d,s,M1,M2=(c[k][ok].astype(float) for k in ('d','s','M1','M2')); cov=c['cov'][ok]; ch=ch[ok]; far=c['far'][ok]
        L=np.linalg.cholesky(cov+1e-12*np.eye(2)[None]); Li=np.linalg.inv(L); K=60; n=len(d); TH=[9,16,25,36,64]
        P0=np.zeros((n,len(TH))); P1=np.zeros((n,len(TH))); PA=np.zeros((n,len(TH))); R=[np.zeros(n) for _ in range(3)]
        for k in range(K):
            z=rng.normal(size=(n,2))
            for t,x in enumerate(TH): P0[:,t]+=(z**2).sum(1)>x
            for M in (M1,M2):
                o=companions(rng,M,d); w=rate(M)*(s/SREF)**0.05*o['left']*(o['a']<200*s); mid=(o['a']>3)&(o['a']<100)
                D=np.c_[o['cx'],o['cy']]*1e3/d[:,None]; y=np.einsum('nij,nj->ni',Li,D)+z; x2=(y**2).sum(1); x0=(z**2).sum(1)
                R[0]+=w*mid; R[1]+=w*~mid
                for t,x in enumerate(TH):
                    dd=(x2>x)*1.-(x0>x); P1[:,t]+=w*mid*dd; PA[:,t]+=w*~mid*dd
        P0/=K; P1/=K; PA/=K
        print('left in the lists for KEEP = 1: %.3f of pairs on 3 to 100 au, %.3f outside'%(R[0].mean()/K,R[1].mean()/K))
        gauss=[np.exp(-x/2) for x in TH]
        for nm,g in (('near',~far),('far',far),('both',ch>-1)):
            N=g.sum(); print(nm,N,'pairs; middle of chi2 %.2f'%np.median(ch[g]))
            for t,x in enumerate(TH):
                O=(ch[g]>x).sum(); b=N*gauss[t]; ex=P1[g,t].sum(); ot=PA[g,t].sum(); kp=(O-b-ot)/ex; print('  over %.0f errors: seen %4d, chance %6.1f, outer and inner orbits %5.1f, 3 to 100 au %6.1f x KEEP -> KEEP = %.2f +- %.2f'%(np.sqrt(x),O,b,ot,ex,kp,np.sqrt(max(O,1))/ex))
        print('t=%.0fs'%(time.time()-t0))
    if what=='nodes':
        n=int(sys.argv[2]) if len(sys.argv)>2 else 60000; out={}; tab=[]
        for i,m in enumerate(MN):
            for j,d in enumerate(DN):
                o=companions(rng,np.full(n,m),np.full(n,d)); k=np.where((o['left']>1e-3)&(o['a']<0.35*32e3))[0]; k=k[np.argsort(o['a'][k])]
                out['%d_%d'%(i,j)]=np.c_[o['a'][k],o['q'][k],o['lp'][k],o['dm'][k]/m,o['kx'][k],o['ky'][k],o['left'][k]].astype(np.float32); tab.append(len(k)/n)
        np.savez(os.path.join(DAT,'second_nodes.npz'),n=n,MN=MN,DN=DN,**out); print('nodes written; share left without KEEP: %.2f to %.2f; t=%.0fs'%(min(tab),max(tab),time.time()-t0))
