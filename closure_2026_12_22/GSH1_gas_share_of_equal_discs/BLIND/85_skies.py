import h5py,os
from core import *
from scipy.spatial import cKDTree
from scipy.optimize import brentq
X='REPO/_external_data/'
if not os.path.exists('simba.npz'):
    f=h5py.File(X+'simba_m100n1024_s50_caesar/m100n1024_140.hdf5','r'); g=f['galaxy_data'];d=g['dicts'];h=f['halo_data'];hd=h['dicts']
    ce=g['central'][:].astype(bool); ph=g['parent_halo_index'][:]
    print('units r2500',dict(hd['virial_quantities.r2500c'].attrs),dict(hd['virial_quantities.m2500c'].attrs))
    q=lambda k:d[k][:]; ms=q('masses.stellar');k=ce&(ms>10**8.8)
    r25=hd['virial_quantities.r2500c'][:][ph];m25=hd['virial_quantities.m2500c'][:][ph];fd=(hd['masses.dm'][:]/hd['masses.total'][:])[ph]
    np.savez('simba.npz',ms=ms[k],hi=q('masses.HI')[k],h2=q('masses.H2')[k],dm30=q('masses.dm_30kpc')[k],r25=r25[k],m25=m25[k],fd=fd[k],kap=q('rotation.total_kappa_rot')[k] if False else q('rotation.gas_kappa_rot')[k],unit=str(dict(hd['virial_quantities.r2500c'].attrs)))
z=np.load('simba.npz'); sf=0.8389
print('Simba centrals',len(z['ms']),z['unit'],np.median(z['r25']),np.median(z['m25']))
# check: M2500c = 2500 rho_c(z) 4/3 pi r^3
rc=3*(.068**2)*1.0991**2/(8*np.pi*G); rr=(3*z['m25']/(4*np.pi*2500*rc))**(1/3); print('r2500 listed over computed physical',np.nanmedian(z['r25']/rr))
rp=rr # physical
ok=(z['hi']>1e7)&(z['dm30']>0)&(z['m25']>0)&np.isfinite(rp)
lm30=np.log10(z['dm30'][ok]); l25=np.log10(z['m25'][ok]*z['fd'][ok]); lr=np.log10(rp[ok]/30); sl=(l25-lm30)/lr; sl=np.where(np.abs(lr)<.1,np.nan,sl); sl=np.where(np.isfinite(sl),np.clip(sl,.3,2.5),np.nanmedian(sl))
P2=np.c_[np.log10(z['ms'][ok]),np.log10(z['hi'][ok])]; T=cKDTree(P2); print('slope of dark mass with radius',np.median(sl))
def simba(ms,mg,r,P):
    d,i=T.query(np.c_[ms,mg-L3],k=25); l=lm30[i].mean(1)+sl[i].mean(1)*np.log10(r/30)
    return G*10**(l+P['dmh']*.67)/r      # a halo mass scale moves the inner dark mass by about two thirds of it
if not os.path.exists('um.npz'):
    dt=np.dtype([('id','i8'),('desc','i8'),('upid','i8'),('fl','i4'),('ud','f4'),('pos','f4',6),('vmp','f4'),('lvmp','f4'),('mp','f4'),('m','f4'),('v','f4'),('r','f4'),('r1','f4'),('r2','f4'),('ra','f4'),('rar','f4'),('auv','f4'),('sm','f4'),('icl','f4'),('sfr','f4'),('osm','f4'),('osfr','f4'),('ouv','f4'),('e','f4')]); print(dt.itemsize)
    fn=X+'universemachine_dr1_bolshoip/sfr_catalog_0.842842.bin'; mm=np.memmap(fn,dt,'r'); out=[]
    for a in range(0,len(mm),400000):
        b=np.array(mm[a:a+400000]); b=b[(b['upid']==-1)&(b['sm']>10**8.3)]; b=b[np.log10(np.clip(b['sfr'],1e-9,None)/b['sm'])>-11]; out.append(np.c_[b['m'],b['v'],b['sm'],b['sfr']].astype('f4'))
    np.savez('um.npz',d=np.concatenate(out))
u=np.load('um.npz')['d'].astype(float); print('UniverseMachine star-forming centrals',len(u)); h=.678; m=u[:,0]/h; lm=np.log10(m); ls=np.log10(u[:,2])
a_=0.842842; Om=.307; Ez=Om/a_**3+1-Om; x_=Om/a_**3/Ez-1; Dv=18*np.pi**2+82*x_-39*x_**2; rcu=3*(.0678**2)*Ez/(8*np.pi*G); Rv=(3*m/(4*np.pi*Dv*rcu))**(1/3); vv=np.sqrt(G*m/Rv)
cg=np.logspace(.3,1.8,200); ratio=np.sqrt(.21621*cg/nfwm(cg)); c=np.interp(u[:,1]/vv,ratio,cg)
b=np.arange(8.4,11.81,.1); k=np.digitize(ls,b)-1; MM=np.array([np.median(lm[k==i]) if (k==i).sum()>10 else np.nan for i in range(len(b)-1)]); CC=np.array([np.median(np.log10(c[k==i])) if (k==i).sum()>10 else np.nan for i in range(len(b)-1)]); bc=b[:-1]+.05; g_=np.isfinite(MM); print('UM halo mass at log star mass 9,10,10.5,11:',np.interp([9,10,10.5,11],bc[g_],MM[g_]),'c',10**np.interp([9,10,10.5,11],bc[g_],CC[g_]))
def um(ms,mg,r,P):
    M=np.interp(ms,bc[g_],MM[g_])+P['dmh']; C=10**(np.interp(ms,bc[g_],CC[g_])+P['dc']); R=(3*10**M/(4*np.pi*Dv*rcu))**(1/3); return FC*G*10**M*nfwm(C*r/R)/nfwm(C)/r
n=load(); n['sg']=np.hypot(n.mass_err,.05); nn=(~n.nb).values; mc=main_cut(n)&(n.mt>9.5).values; a=n[mc]
S=Sample(a.ms,a.mg,a.sg,a.W_50,a.s_inc,pool_ms=n.ms.values[nn],pool_mg=n.mg.values[nn])
import pickle; R={}
for lab,mo in(('simba',simba),('universemachine',um),('law canonical, same discs','law'),('law alt, same discs','lawalt')):
    ft='alt' if mo=='lawalt' else 'canonical'; mo='law' if mo=='lawalt' else mo
    bt,sy=S.syst(mo,ft); ch=S.boot(mo,ft,n=60); e=np.sqrt(ch**2+sum(v*v for v in sy.values())); y=S.beta(mo,ft,full=True)[3]
    print('%-28s n %d beta %.4f +- %.4f z %.2f %s, median miss %.3f'%(lab,len(a),bt,e,bt/e,word(bt/e),np.median(y)),{k:round(v,4) for k,v in sy.items()},flush=True); R[lab]=(bt,e,bt/e)
json.dump(R,open('skies.json','w'))
