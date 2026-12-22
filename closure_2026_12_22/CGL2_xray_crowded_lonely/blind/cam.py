# camera response, calibration, emissivity folding, beam-in-aperture
import numpy as np
from astropy.io import fits
from scipy.special import ellipe
B='SCRATCH/blind_x/'; R='REPO'
NH=3e20
def absb(E): return np.exp(-NH*2e-22*E**(-8/3))
a=fits.getdata(B+'sp/em01_002123_020_ARF_00008_c010.fits','SPECRESP'); h=fits.open(B+'sp/em01_002123_020_RMF_00008_c010.fits')
elo,ehi=np.array(a['ENERG_LO'],float),np.array(a['ENERG_HI'],float); em=.5*(elo+ehi); arf=np.array(a['SPECRESP'],float)
corr={k:np.array(a[k],float) for k in('CORRCOMB','CORRPSF','CORRVIGN')}
eb=h['EBOUNDS'].data; cm=.5*(eb['E_MIN']+eb['E_MAX']); mm=h['MATRIX'].data; fch0=h['MATRIX'].header.get('TLMIN4',1)
mat=np.zeros((len(mm),len(eb)))
for i,r in enumerate(mm):
    f=np.atleast_1d(r['F_CHAN']);n=np.atleast_1d(r['N_CHAN']);v=np.asarray(r['MATRIX']);k=0
    for g in range(r['N_GRP']): mat[i,f[g]-fch0:f[g]-fch0+n[g]]=v[k:k+n[g]];k+=n[g]
rm_e=.5*(np.array(mm['ENERG_LO'],float)+np.array(mm['ENERG_HI'],float))
def band(lo,hi): return mat[:,(cm>=lo)&(cm<hi)].sum(1)
def make(lo,hi,ref=(0.6,2.3),ecf=5.253e11):
    # effective area (cm2) into the PI band, normalised with the photon-index-2 power law
    E=np.geomspace(.1,12,60001); e=.5*(E[1:]+E[:-1]); dE=np.diff(E)
    ar=np.interp(e,em,arf,right=0); pl=e**-2.*absb(e)
    flux=(pl*e*dE)[(e>=.2)&(e<=5)].sum()*1.602177e-9
    cref=(pl*ar*np.interp(e,rm_e,band(*ref))*dE).sum()
    K=ecf/(cref/flux)
    return e,ar*np.interp(e,rm_e,band(lo,hi))*K,K
e_g,A_g,K=make(.6,2.3)
d=np.load(R+'/_external_data/exr1r_erass1/apec_fine_table.npz'); kTg=d['kT']; Eb=np.geomspace(1e-3,60,40001); Em=np.sqrt(Eb[1:]*Eb[:-1])
_h=d['hhe']; _m=d['met']
def fold(zs,Zm,e=e_g,A=A_g):
    # counts cm^5/s -> [kT, z] : photons per n_e n_H times area times absorption, observed energies
    out=np.empty((len(kTg),len(zs)))
    for j,z in enumerate(zs):
        eo=Em/(1+z); w=np.interp(eo,e,A,left=0,right=0)*absb(eo); out[:,j]=(_h@w)+Zm*(_m@w)
    return out
def lum(Zm,lo=.5,hi=2.): # erg cm3/s in rest-frame band per n_e n_H
    k=(Em>=lo)&(Em<hi); return ((_h[:,k]+Zm*_m[:,k])@Em[k])*1.602177e-9
# beam: density 1/(2 pi) s (u^2+s^2)^-1.5 ; fraction of light at offset b inside radius Rap
def Pin(b,Rap,s,n=400):
    b=np.asarray(b,float); x,w=np.polynomial.legendre.leggauss(n); r=.5*Rap*(x+1); w=.5*Rap*w
    Am=(b[...,None]-r)**2+s*s; Ap=(b[...,None]+r)**2+s*s; m=1-Am/Ap
    return (r*w*4*ellipe(m)/(Am*np.sqrt(Ap))*s/(2*np.pi)).sum(-1)
if __name__=='__main__':
    print('norm factor on source ARF',K,'peak on-axis area',np.interp([.7,1,1.25,1.5,2],em,arf)*K)
    print({k:(v.min(),v.max(),np.interp([.7,1,1.5,2,2.2],em,v)) for k,v in corr.items()})
    print('band redistribution at .4,.55,.65,1,1.5,2.2,2.35,2.6',np.interp([.4,.55,.65,1,1.5,2.2,2.35,2.6],rm_e,band(.6,2.3)))
    print('row sums rmf',mat.sum(1)[[100,300,600]])
    print('kT grid',kTg[0],kTg[-1])
    print('beam: on-centre 15 arcsec',Pin(0.,15,8.66),'60',Pin(0.,60,8.66),1-1/np.hypot(1,60/8.66),'offset far',Pin(100.,60,8.66),'inside edge',Pin(np.array([30.,59.,61.]),60,8.66))
    # check beam vs Monte Carlo
    rg=np.random.default_rng(0);u=rg.random(4000000);rr=8.66*np.sqrt(1/(1-u)**2-1);p=rg.uniform(0,2*np.pi,u.size)
    for b in (30,59,61,100): print(b,(np.hypot(b+rr*np.cos(p),rr*np.sin(p))<60).mean())
    F=fold([0.,.1,.3,.5],.3); l=lum(.3)
    for t in(.2,.5,1,3): 
        i=np.argmin(abs(kTg-t)); print('kT',kTg[i],'Lambda 0.5-2 erg',l[i],'counts/s per (photon folding)',F[i], 'counts per erg/cm2 (z=0, rest .5-2)',F[i,0]/l[i])
