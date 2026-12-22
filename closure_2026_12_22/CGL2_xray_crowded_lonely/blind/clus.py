# known eRASS1 clusters inside the tiles: seen counts over predicted counts
import numpy as np,warnings
warnings.simplefilter('ignore')
from multiprocessing import Pool
from astropy.io import fits
from scipy.stats import norm
import count as ct
from count import *
from cam import fold,lum,kTg,make,Pin
R='REPO'
if __name__=='__main__':
    d=fits.open(R+'/_external_data/erass1_clusters_bulbul2024/erass1cl_primary_v3.2.fits')[1].data
    names_c=[n for n in d.names if n in('RA','DEC','BEST_Z','R500','L500_0520','KT','CTS500','EXT_LIKE','PCONT','CR500','EXP','ML_EXP','NH','LCAT_NORM')]; print(names_c)
    f={n:np.array(d[n],float) for n in names_c}
    t,x,y,c=tile(f['RA'],f['DEC']); k=(c>0)&(x>100)&(x<3139)&(y>100)&(y<3139)&(f['BEST_Z']>.05)&(f['BEST_Z']<.8)&(f['R500']>100)&(f['L500_0520']>0)
    f={a:b[k] for a,b in f.items()};t,x,y=t[k],x[k],y[k]
    M=np.stack([np.load(B+'cache/'+str(n)+'.npz')['e'] for n in names]); ce=cenexp(t,x,y,M); k=ce>=5; f={a:b[k] for a,b in f.items()};t,x,y,ce=t[k],x[k],y[k],ce[k]
    print('clusters on tiles',len(t))
    z=f['BEST_Z']; Rk=f['R500']; s=rpix(z)
    # annuli: 0-R500 and background 3-5 R500 in the same tile, clipped by sectors (12 sectors, median)
    cnt=np.empty(len(t));bg=np.empty(len(t));ex=np.empty(len(t));cw=np.empty(len(t))
    for i in range(len(t)):
        D=np.load(B+'cache/'+str(names[t[i]])+'.npz'); q=np.hypot(D['x']-x[i],D['y']-y[i])/s[i]/Rk[i]; e=D['e']; px=np.arange(810)*4+1.5
        X,Y=np.meshgrid(px-x[i],px-y[i]); u=np.hypot(X,Y)/s[i]/Rk[i]; a4=(4*PIX/60)**2
        cnt[i]=(q<1).sum(); EE=(e[u<1]).sum()*a4; ex[i]=e[u<1].mean()
        ph=np.arctan2(D['y']-y[i],D['x']-x[i]); pu=np.arctan2(Y,X); m=(q>2.5)&(q<4); mu=(u>2.5)&(u<4)
        h=np.histogram(ph[m],12,(-np.pi,np.pi))[0]; he=np.histogram(pu[mu],12,(-np.pi,np.pi),weights=e[mu])[0]*a4; g=he>.3*he.max(); bg[i]=np.median(h[g]/he[g])*EE
    T=np.where(np.isfinite(f['KT'])&(f['KT']>.1),f['KT'],np.nan); 
    M500=np.nan; T0=np.where(np.isnan(T),3*(f['L500_0520']/50)**.35,T)
    zz=np.linspace(.05,.8,31); F=fold(zz,.3); l=lum(.3); lr=np.log(kTg)
    A2=make(.2,2.3)
    F2=fold(zz,.3,A2[0],A2[1])
    def conv(F,T,z): 
        o=np.empty(len(z))
        for i in range(len(z)):
            v=np.array([np.interp(np.log(T[i]),lr,F[:,j]/l) for j in (np.searchsorted(zz,z[i])-1,np.searchsorted(zz,z[i]))]); j=np.searchsorted(zz,z[i])-1; o[i]=np.interp(z[i],zz[j:j+2],v)
        return o*(1+z)/(4*np.pi*(dL(z)*3.0856776e24)**2)
    # beam loss for a beta model (beta 2/3, core 0.15 R500) cut at 2 R500, relative to its cylinder R500
    sg=8.66/206264.806*dA(z)*1e3; loss=np.empty(len(z)); b=np.linspace(0,3,1500)
    for i in range(len(z)):
        S=(1+(b/.15)**2)**-1.5; P=Pin(b,1.,sg[i]/Rk[i],1200); loss[i]=(S*P*b).sum()/(S*b*(b<1)).sum()
    pr=f['L500_0520']*1e42*conv(F,T0,z)*ex*loss; pr2=f['L500_0520']*1e42*conv(F2,T0,z)*ex
    see=cnt-bg; er=np.sqrt(cnt+bg*.1)
    print('KT finite',np.isfinite(T).sum(),'kT median',np.nanmedian(T),'loss median',np.median(loss))
    for lab,m in (('all',np.ones(len(z),bool)),('z<.2',z<.2),('z>=.2',z>=.2),('kT<2',T0<2),('CTS>30',f['CTS500']>30),('CTS>100',f['CTS500']>100)):
        r=see[m]/pr[m]; print(lab,m.sum(),'sum seen/sum predicted %.3f'%(see[m].sum()/pr[m].sum()),'median ratio %.3f'%np.median(r),'16-84',np.round(np.percentile(r,[16,84]),3),'weighted(1/err) %.3f +- %.3f'%((see*pr/er**2)[m].sum()/(pr**2/er**2)[m].sum(),1/np.sqrt((pr**2/er**2)[m].sum())),'| catalogue CTS500 / my predicted 0.2-2.3 counts median %.3f'%np.median(f['CTS500'][m]/pr2[m]),'| seen 0.6-2.3 / CTS500 median %.3f'%np.median(see[m]/f['CTS500'][m]))
