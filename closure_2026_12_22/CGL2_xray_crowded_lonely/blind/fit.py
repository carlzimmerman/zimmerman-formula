import numpy as np,sys
from lib import *
from model import get,rates,solve,CFG,FG
from cam import fold,lum,kTg
def Lconv(z,kT=.7,Zm=.3): # counts/s per erg/s (rest 0.5-2 keV)
    zz=np.linspace(.05,.6,23); F=fold(zz,Zm); l=lum(Zm); f=np.array([np.interp(np.log(kT),np.log(kTg),F[:,j]/l) for j in range(len(zz))])
    return np.interp(z,zz,f)*(1+z)/(4*np.pi*(dL(z)*3.0856776e24)**2)
def setup(s=1,mask=None,use=None):
    g,e=load(s); b=background(g,e,use); ok=b['n']>=20
    if mask is not None: ok&=mask(g)
    p=patches(g); o={}
    for nm,qq in GROUPS:
        sel=ok&np.isin(g['q'],qq); w=weights(g['m'],g['red'],sel)*g['red']; k=np.where(w>0)[0]
        o[nm]=dict(w=w[k],m=g['m'][k],z=g['z'][k],t=g['tx'][k],Xa=(g['C']-b['Ba'])[k,0],Xb=(g['C']-b['Bb'])[k,0],E=g['E'][k,0],fl=b['fg'][k,0],p=p[k],C=g['C'][k,0])
    return o
def fits(d,T,za=0.,zb=0.):
    # za, zb: extra zero level per unit exposure-area for versions a, b
    w=d['w']; R=rates(T[0],d['m'],d['z'])*d['t'][:,None]*w[:,None]; u=~d['fl']; xa=w*(d['Xa']-za*d['E']); xb=w*(d['Xb']-zb*d['E'])
    U=np.unique(d['p']); n=len(U); J=lambda v:np.sqrt((n-1)/n*((v-v.mean(0))**2).sum(0))
    pid=np.searchsorted(U,d['p'])
    def by(v): return np.array([np.bincount(pid,v[:,j],n) for j in range(v.shape[1])]).T
    Ra=by(R);Rr=by(R*u[:,None]);Rf=Ra-Rr; Xa=by(xa[:,None])[:,0]; Xr=by((xb*u)[:,None])[:,0]; Xf=by((xb*~u)[:,None])[:,0]; Wf=np.bincount(pid,w*~u,n);W=np.bincount(pid,w,n); Wr=W-Wf
    # mean excess and jackknife error of the mean, turned back into sums
    def me(X,Wt): m=X.sum()/Wt.sum(); return m,J((X.sum()-X)/(Wt.sum()-Wt))
    ma,sa=me(Xa,W); mr,sr=me(Xr,Wr)
    fa=[solve(Ra.sum(0),(ma+c*sa)*W.sum()) for c in(-2,0,2)]
    fr=[solve(Rr.sum(0),(mr+c*sr)*Wr.sum()) for c in(-2,0,2)]
    phi=Wf.sum()/W.sum(); fb=solve(Rf.sum(0),Xf.sum()) if Wf.sum()>0 else 0.
    if Wf.sum()>0:
        fbj=np.array([solve(Rf.sum(0)-Rf[k],Xf.sum()-Xf[k]) for k in range(n)]); sb=J(fbj)
        cj=np.array([ (1-(ph:=(Wf.sum()-Wf[k])/(W.sum()-W[k])))*solve(Rr.sum(0)-Rr[k],Xr.sum()-Xr[k])+ph*fbj[k] for k in range(n)]); sc=J(cj)
    else: sb=sc=0
    fc=[(1-phi)*x+phi*fb for x in fr]
    return dict(a=fa,r=fr,phi=phi,fb=fb,sb=sb,c=fc,sc=sc,ma=ma,sa=sa,mr=mr,sr=sr)
fmt=lambda v:'%6.2f [%5.2f,%6.2f]'%(v[1],v[0],v[2])
def zero(d):
    u=~d['fl']; return (d['w']*d['Xa']).sum()/(d['w']*d['E']).sum(),(d['w']*d['Xb'])[u].sum()/(d['w']*d['E'])[u].sum()
if __name__=='__main__':
    s=int(sys.argv[1]) if len(sys.argv)>1 else 1
    o=setup(s); print('empties set',s)
    for nm,d in o.items():
        for kT in(.7,):
            c=Lconv(d['z'],kT); w=d['w']; u=~d['fl']; P=d['p']
            f=lambda k:np.array([(w*d['Xa'])[k].sum()/(w*d['t']*c)[k].sum(),(w*d['Xb']*u)[k].sum()/(w*d['t']*c*u)[k].sum(),np.average((d['Xa']/d['t']/c)[k],weights=w[k])])
            v=f(np.ones(len(w),bool)); er=jk(f,P); print('L0.5-2 inside 250 kpc [1e41 erg/s], kT',kT,nm,'(a) %.3f+-%.3f (b rest) %.3f+-%.3f  plain mean of L_i (a) %.3f+-%.3f'%tuple(np.ravel(np.c_[v,er])/1e41))
    for a0 in(9.3603e-11,1.1312e-10):
        for cfg in CFG:
            for nm in('CROWDED','LONELY'):
                d=o['Q4=CROWDED' if nm=='CROWDED' else 'LONELY Q1+2']; T=get(cfg,.89 if nm=='CROWDED' else 0.,a0)[0]
                for lab,(za,zb) in ([('own zero',(0,0))]+([('lonely zero',zero(o['LONELY Q1+2']))] if nm=='CROWDED' else [])):
                    r=fits(d,T,za,zb)
                    print('a0 %.4e %-11s %-7s %-11s (a) f %s | (b) rest %s phi %.4f f_bright %.1f+-%.1f comb %s jk+-%.2f'%(a0,cfg,nm,lab,fmt(r['a']),fmt(r['r']),r['phi'],r['fb'],r['sb'],fmt(r['c']),r['sc']))
