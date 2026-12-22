import sys; sys.path.insert(0,'.')
from lib import *; from scipy.spatial import cKDTree; import time
if __name__=='__main__':
    t0=time.time(); d=load(); G=np.load(H+'gal.npz'); aux=np.load(H+'aux.npz'); i=G['i']; pat,ok=aux['pat'],aux['ok']
    R0,R1=np.load(H+'ran0.npz'),np.load(H+'ran1.npz'); keep=np.zeros(len(d['z']),bool); keep[i[ok]]=True; keep|=~d['red']; z=d['z'][i]
    W={g:weights(d,GROUPS[g],keep)[0][i] for g in GROUPS}
    xyz=lambda ra,de:np.c_[np.cos(np.radians(de))*np.cos(np.radians(ra)),np.cos(np.radians(de))*np.sin(np.radians(ra)),np.sin(np.radians(de))]
    # neighbours from the whole star-mass-limited catalogue (log mass > 10.6), rings as in the stack, two depth choices
    cat=xyz(d['ra'],d['dec']); cz=d['z']; K=np.array([250,500,1000,2000.])
    def counts(ra,de,zz):
        out=np.zeros((len(zz),2,4)); X=xyz(ra,de)
        allt=cKDTree(cat)
        for lo in np.arange(.1,.5,.02):
            s=np.where((zz>=lo)&(zz<lo+.02))[0]
            if not len(s): continue
            t=cKDTree(cat[np.abs(cz-lo-.01)<.05])
            for k,R_ in enumerate(K):
                rad=2*np.sin(R_/DA(zz[s])/2); out[s,0,k]=t.query_ball_point(X[s],rad,return_length=True); out[s,1,k]=allt.query_ball_point(X[s],rad,return_length=True)
        out[...,1:]-=out[...,:-1].copy(); return out
    cg=counts(d['ra'][i],d['dec'][i],z); cg[:,:,0]-=1
    # random places: use only those inside the galaxy footprint (some catalogue galaxy within 0.15 deg)
    rn=[]; foot=[]
    allt=cKDTree(cat)
    for s in range(4):
        a,b=R0['ra'][:,s],R0['dec'][:,s]; foot.append(allt.query(xyz(a,b))[0]<np.radians(.15)); rn.append(counts(a,b,z))
    rn=np.array(rn); foot=np.array(foot); print('random places inside the galaxy footprint:',round(foot.mean(),3))
    m0=(rn*foot[...,None,None]).sum(0)/np.maximum(foot.sum(0),1)[:,None,None]; hf=foot.sum(0)>0
    for k,nm in enumerate(('|dz|<0.05','all z')):
        print(nm,'mean count of catalogue galaxies per ring')
        for g in('Q1','Q2','Q3','Q4','LONELY'):
            w=W[g]*hf; M=lambda x:(w[:,None]*x).sum(0)/w.sum(); print(f'  {g:7s} galaxies',np.round(M(cg[:,k]),3),' empty places',np.round(M(m0[:,k]),3),' ratio',np.round(M(cg[:,k])/M(m0[:,k]),3))
    fm=lambda T,C:' '.join(f'{a/1e-8:7.2f}+-{b/1e-8:5.2f}' for a,b in zip(T,np.sqrt(np.diag(C))))
    ry=R0['y'].transpose(1,0,2,3); rin=np.nansum(np.where(foot[...,None,None],ry,0),0)/np.maximum(foot.sum(0),1)[:,None,None]
    rb=(np.nansum(R0['y'],1)+np.nansum(R1['y'],1))/(R0['n']+R1['n'])[:,None,None]
    # all 8 empties as list for clipping
    Y8=np.concatenate([R0['y'],R1['y']],1)
    print('stack rows: 4 rings + 2000-3000')
    for g in('LONELY','CROWDED'):
        for m,mn in enumerate(('dust-cleaned','standard')):
            w=W[g]
            T,C,_=stack(w,np.where(ok[:,None],G['y'][:,m]-rb[:,m],0),pat); print(f' {g} {mn} 8 empties each             ',fm(T,C))
            T,C,_=stack(w*hf,np.where((ok&hf)[:,None],G['y'][:,m]-rin[:,m],0),pat); print(f' {g} {mn} empties in footprint only   ',fm(T,C))
            # clip the same way for both: drop a place when |y - median| of the 500-1000 ring exceeds 4 robust sigma
            med=np.nanmedian(Y8[:,:,m,2]); sg=1.4826*np.nanmedian(np.abs(Y8[:,:,m,2]-med))
            cg4=(np.abs(G['y'][:,m,2]-med)<4*sg)&ok; cr=np.abs(Y8[:,:,m,2]-med)<4*sg; n=cr.sum(1); rc=np.where(cr[...,None],Y8[:,:,m],0).sum(1)/np.maximum(n,1)[:,None]
            T,C,_=stack(w*cg4*(n>0),np.where((cg4&(n>0))[:,None],G['y'][:,m]-rc,0),pat); print(f' {g} {mn} clipped 4 sigma             ',fm(T,C),' dropped',round(1-(w*cg4).sum()/w.sum(),4),'galaxies',round(1-np.nanmean(cr),4),'empties')
            v=np.where(ok[:,None],G['y'][:,m]-rb[:,m],0); T,C,_=stack(w,v-v[:,4:5],pat); print(f' {g} {mn} minus own 2000-3000 ring     ',fm(T[:4],C[:4,:4]))
    # weights matched inside each redshift slice too
    print('weights matched in star mass AND redshift slice'); b=~d['red']&d['s']
    for g in('LONELY','CROWDED'):
        w=np.zeros(len(d['z'])); q=np.isin(d['q'],GROUPS[g])&d['s']&keep
        for s in range(8):
            for c in range(8):
                r=q&d['red']&(d['sl']==s)&(d['cell']==c); nb=(q&b&(d['sl']==s)&(d['cell']==c)).sum(); w[r]=min(r.sum(),nb)/max(r.sum(),1)
        w=w[i]
        for m in(0,1): T,C,_=stack(w,np.where(ok[:,None],G['y'][:,m]-rb[:,m],0),pat); print(f'  {g} {["dust-cleaned","standard"][m]} mean z {(w*z).sum()/w.sum():.3f}',fm(T,C))
    # all red together, no weights
    for m in(0,1): T,C,_=stack(ok*1.,np.where(ok[:,None],G['y'][:,m]-rb[:,m],0),pat); print('  ALL red unweighted',["dust-cleaned","standard"][m],fm(T,C))
    print(round(time.time()-t0,1),'s')
