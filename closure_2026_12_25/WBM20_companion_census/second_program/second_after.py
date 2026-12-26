"""WBM20, second program, part 5, written AFTER the reading: information, no vote, changes nothing in second_read.out.
(a) checks G2 and G3 again with the errors widened by the spread of single pairs that is really seen; (b) made-up skies with as many hidden stars as the fit found: scatter of beta, and how often G2 and G3 fail when nothing is wrong.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, numpy as np, second_fit as F
from scipy.stats import chi2
P=F.pairs(); ED=[0,.3,1,3,10,30,100,1e9]
def checks(m,x):
    w=m['w']*m['inn']; j=np.searchsorted(ED,x)-1; q=j*4+P['group']; r=m['y']-m['my']; n=np.bincount(q,m['inn'],28); W=np.bincount(q,w,28); D=np.bincount(q,w*r,28)/np.maximum(W,1e-9); ok=n>=20; c28=np.sum((D*D*W)[ok]); Wj=np.bincount(j,w,7); c7=np.sum((np.bincount(j,w*r,7)/Wj)**2*Wj)
    k=m['inn']&(x>6); md=np.median(P['sig'][k]); o=[]
    for u in (k&(P['sig']<md),k&(P['sig']>=md)): o+=[np.sum(m['w'][u]*r[u])/m['w'][u].sum(),1/np.sqrt(m['w'][u].sum())]
    return c28,ok.sum()-6,c7,(o[0]-o[2])/np.hypot(o[1],o[3]),np.sqrt(np.sum(w*r*r)/m['inn'].sum())
v=F.motions(); ut=np.sum(v*P['tv'],1)/P['vc']; ur=np.sum(v*P['u'],1)/P['vc']
for f in ('can','alt'):
    Q=F.loadb(f,'main'); m=F.fit(Q,P,ut,ur); c28,d,c7,z,s=checks(m,P['x'][f]); print('%s: as read: 28 cells chance %.4f, seven bins %.4f, G3 %.1f errors; with errors times %.3f: %.4f, %.4f, %.1f'%(f,chi2.sf(c28,d),chi2.sf(c7,4),z,s,chi2.sf(c28/s**2,d),chi2.sf(c7/s**2,4),z/s),flush=True)
    L=F.lib(Q['row']); hid=F.Hidden(Q['row']); fs=m['t'][6:10]; c=m['t'][14]
    for tr in (0,1):
        R=[]
        for i in range(12):
            u,_=F.sky(np.random.default_rng([77,i,tr,ord(f[0])]),P,Q,L,hid,f,tr,fs=fs,c=c); a=F.fit(Q,P,u[:,0],u[:,1]); R.append((a['t'][0],a['er'][0])+checks(a,P['x'][f]))
        R=np.array(R); print('  12 made-up skies with fs = %s, c = %.2f, truth %d: beta %.3f, scatter %.3f, stated %.3f; spread over expected %.3f; G2 fails (28 cells / seven bins) %d / %d times; |G3| over 2.5: %d times; largest %.1f'%(fs.round(2),c,tr,R[:,0].mean(),R[:,0].std(ddof=1),R[:,1].mean(),R[:,6].mean(),(chi2.sf(R[:,2],R[:,3])<.003).sum(),(chi2.sf(R[:,4],4)<.003).sum(),(abs(R[:,5])>2.5).sum(),abs(R[:,5]).max()),flush=True)
