import sys; sys.path.insert(0,'.')
import model; from model import *; import time, warnings; warnings.filterwarnings('ignore')
S8=lambda T,e=None:' '.join(f'{a/1e-8:7.2f}'+('' if e is None else f'+-{b/1e-8:5.2f}') for a,b in zip(T,T if e is None else e))
def show(nm,w,v,pat,k=5):
    T,C,n=stack(w,v,pat); print(f'  {nm:58s}',S8(T[:k],np.sqrt(np.diag(C))[:k])); return T,C
if __name__=='__main__':
    t0=time.time(); d=load(); G=np.load(H+'gal.npz'); aux=np.load(H+'aux.npz'); i=G['i']; pat,ok=aux['pat'],aux['ok']
    R0,R1=np.load(H+'ran0.npz'),np.load(H+'ran1.npz'); r0,r1=np.nanmean(R0['y'],1),np.nanmean(R1['y'],1)
    keep=np.zeros(len(d['z']),bool); keep[i[ok]]=True; keep|=~d['red']; z=d['z'][i]
    W={g:weights(d,GROUPS[g],keep)[0][i] for g in GROUPS}; f0=lambda v:np.where(ok[:,None],v,0)
    a0=9.3603e-11
    print('== PLANTED SOURCE: f 6.05, crowded companions, star mass 10^11.05, beam by a separate 2D FFT')
    zb=np.arange(.1125,.5,.025); pi=np.clip(((z-.1)/.025).astype(int),0,15); from scipy.ndimage import gaussian_filter
    model.MC=np.array([11.05]); p0ra,p0de=R1['ra'][:,0],R1['dec'][:,0]
    for Rg in(400.,1000.):
        dp=.05; ax=(np.arange(-500,501))*dp; prof=np.zeros((16,520))
        r,P,_=profile(6.05,10**11.05,Rg,a0,.89); rg=np.r_[0,np.geomspace(.2,1000,700)]; yp=yprof(rg,r,P)
        for k,zz in enumerate(zb):
            am=np.degrees(1/DA(zz))*60; o=(np.arange(3)-1)*dp/3; im=0
            for a in o:
                for b in o: im=im+np.interp(np.hypot(ax[:,None]+a,ax[None,:]+b)/am,rg,yp,right=0)/9
            im=gaussian_filter(im,SB/dp,mode='constant',truncate=6); prof[k,:500]=im[500,500:1000]
        q=np.where((W['CROWDED']>0))[0]
        zq=zb[pi[q]]  # sources at the bin-centre redshift
        a,_,_,_=measure(p0ra[q],p0de[q],zq,prof=prof,dprof=dp/60,pidx=pi[q]); b,_,_,_=measure(p0ra[q],p0de[q],zq)
        w=W['CROWDED'][q]; g=np.isfinite(a[:,0,0,0])&np.isfinite(b[:,0,0,0]); w=w*g
        rec=(w[:,None]*np.nan_to_num(a-b)[:,0,0,:4]).sum(0)/w.sum()
        H2=np.histogram(z[q],bins=np.arange(.1,.5001,.025),weights=w)[0][:,None]/w.sum(); model.RESP=None; T=table(H2,Rg,a0,.89)
        print(f' R_g {Rg:.0f}: ring means recovered',S8(rec),'| model',S8(mod(T,np.array(6.05))),'| ratio',np.round(rec[:3]/mod(T,np.array(6.05))[:3],4))
        full=np.nan_to_num(a[:,0,0])-r0[q,0]; TT,CC,_=stack(w,np.where(ok[q][:,None],full,0),pat[q])
        for nm,c in(('U',0),('C',1)): x=fit(TT[:4],CC[:4,:4],T,c); print(f'   planted in the real map at empty places, fit {nm}: f {x[0]:.2f} [{x[1]:.2f},{x[2]:.2f}] chi2 {x[3]:.2f} (put in 6.05)')
        x=fit(rec,CC[:4,:4],T,0); print(f'   noise-free fit: f {x[0]:.2f}')
    print('== EMPTY PLACES AS GALAXIES')
    q=np.arange(len(i)); rr,dd=randoms(p0ra,p0de,10,303); e,_,_,ne=measure(rr,dd,z,nkeep=4); en=np.nanmean(e,1); g=ok&(ne>=3)&np.isfinite(R1['y'][:,0,0,0])
    for G2 in('LONELY','CROWDED'):
        for m in(0,1):
            show(f'{G2} {["dust-cleaned","standard"][m]}: one empty place each minus its own empties',W[G2]*g,np.where(g[:,None],R1['y'][:,0,m]-en[:,m],0),pat)
            show(f'{G2} {["dust-cleaned","standard"][m]}: set 2 minus set 1',W[G2],f0(r1[:,m]-r0[:,m]),pat)
    print('== REDSHIFT HALVES (both random sets together, 8 per galaxy)')
    rb=(np.nansum(R0['y'],1)+np.nansum(R1['y'],1))/(R0['n']+R1['n'])[:,None,None]
    out={}
    for G2 in('LONELY','CROWDED'):
        for nm,c in(('all z',z>0),('lower half dropped (z>0.33)',z>.33),('upper half dropped (z<0.33)',z<=.33)):
            for m in(0,1):
                T,C=show(f'{G2} {["dust-cleaned","standard"][m]} {nm}',W[G2]*c,f0(G['y'][:,m]-rb[:,m]),pat); out[f'{G2}|{nm}|{m}|T'],out[f'{G2}|{nm}|{m}|C']=T,C
    print('== MAP DIFFERENCE dust-cleaned minus standard, galaxies minus empties')
    D=(G['y'][:,0]-G['y'][:,1])-(rb[:,0]-rb[:,1])
    for g2 in GROUPS: show(g2,W[g2],f0(D),pat)
    np.savez(H+'halves.npz',**out); print(round(time.time()-t0,1),'s')
