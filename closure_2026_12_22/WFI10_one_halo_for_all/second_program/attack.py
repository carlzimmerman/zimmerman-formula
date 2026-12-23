from second import *
import sys
OL,OR=np.load('O_lens.npy'),np.load('O_rand.npy'); LS={k:(sums(OL,k),sums(OR,k)) for k in ('main','36','46','zb')}; del OL,OR
sky=np.load('../fsk1/sky.npz'); ii,jj=((LZ_['ra']-120)/.1).astype(int),((LZ_['de']+7)/.1).astype(int); fresh=sky['FRESH'][ii,jj]
base=LZ_['lone'].copy(); fl0=LZ_['flag']==0
SK0=None
def row(name,kind='main',iso='lone',rings=slice(0,7),W=None,mask=None,sim={},cnt=True,cs={},fs=(1.,.5,0.),n0=0):
    sim=dict(dict(seeds=1),**sim); MD.N0=n0; LZ_['tmp']=LZ_[iso]&(True if mask is None else mask); lts={}
    for f in fs if cnt else (1.,): 
        lts[f]=light(iso='tmp',W=W,rings=rings,simkw=sim,Ls=LS[kind],orf=f,colours=(f==1.))
        for o in lts[f]: o['rings']=rings
    l=lts[1.]; a=np.array([o['a'] for o in l]); e=np.array([o['e'] for o in l]); R=ratio(l); s=f"{name:46s} a {a.round(3)} +- {e.round(3)} mean {a.mean():.3f} blue/red {R[0]:.2f}+-{R[1]:.2f} shifts {np.round([o['shift'] for o in l],3)}"
    if cnt:
        sk=[[skycount(c,s_,iso=iso,**cs) for s_ in range(3)] for c in range(3)]; x=[]
        for f in fs:
            sm=[[simcount(c,s_,sk[c][s_],orf=f,**sim) for s_ in range(3)] for c in range(3)]; b=bestl(lts[f],sk,sm); x.append((f,round(b.fun,1),b.x.round(2).tolist()))
            if f==1.: s+=' as-is ratio by class '+str(np.round([sum(sk[c][q]['net']*sk[c][q]['n'] for q in range(3))/sum(sm[c][q]['net'][KG==0][0]*sk[c][q]['n'] for q in range(3)) for c in range(3)],2))
        s+=' chi2 best (orphans, chi2, shifts) '+str(x)
    P(s); MD.N0=0
if __name__=='__main__':
    P('KiDS lenses on sky first read by FSK1 (fresh):',fresh.mean().round(3))
    row('as it is, one draw')
    row('source bins 3 to 6 only',kind='36'); row('source bins 4 to 6 only',kind='46',cnt=False); row('single sources behind z + 0.2, all bins',kind='zb')
    row('without 60 to 95 kpc',rings=slice(2,7)); row('without 95 to 189 kpc',rings=np.array([0,1,5,6]),cnt=False); row('without 189 to 300 kpc',rings=slice(0,5)); row('all rings to 1 Mpc',rings=slice(0,11))
    row('area 2600',sim=dict(area=2600.)); row('area 3000',sim=dict(area=3000.))
    row('0.1 dex more scatter, matched again',sim=dict(scat=.1)); row('0.2 dex more scatter',sim=dict(scat=.2)); row('0.3 dex more scatter',sim=dict(scat=.3))
    row('lone by 0.5 dex on both sides',iso='lone5',sim=dict(dm=.5)); row('lone without margin on both sides',iso='lone0',sim=dict(dm=0.))
    row('sharp edge at the virial radius',sim=dict(prof='cut')); row('no edge',sim=dict(prof='nfw'))
    row('lenses weighted by 1 over chance of a redshift',W=1/LZ_['ph'],cnt=False); row('DESI redshifts only',mask=fl0,cnt=False); row('lenses below z 0.2',mask=LZ_['z']<.2,cnt=False); row('fresh sky',mask=fresh,cnt=False); row('old sky',mask=~fresh,cnt=False)
    for t in (0,1): row('RA half %d'%t,mask=(pat>=20)==bool(t),cnt=False)
    row('satellites as hosts weighted too',sim=dict(sat0=False)); row('companions 100 to 500 kpc only',n0=2); row('companions 60 to 500 kpc only',n0=1); row('companions not weighted for missing redshifts',cs=dict(weight=False,hw=False),fs=(1.,.5,0.))
