from core import *
n=load(); m=main_cut(n); pool=(~n.nb).values
ms,mg=n.ms.values[pool],n.mg.values[pool]; sg=np.hypot(n.mass_err.values[pool],.05); w=n.W_50.values[pool]; inc=n.s_inc.values[pool]
N=len(ms); g=dens_grad(ms,mg,ms,mg)
rg=np.random.default_rng(5)
def truth(sig,rg):
    # draw true masses with the right spread: shrink, then posterior scatter from the 2-D Gaussian of the sample
    C=np.cov(np.c_[ms,mg].T); E=np.diag([sig**2,np.mean(sg**2)]); Post=E-E@np.linalg.inv(C)@E
    t=np.c_[ms,mg]+g*np.c_[np.full(N,sig**2),sg**2]+rg.standard_normal((N,2))@np.linalg.cholesky(Post).T
    return t[:,0],t[:,1]
def run(bp,sig=.12,sig_used=None,ft='canonical',tilt=4.,scat=.05,rg=rg,ems0=False):
    tm,tg=truth(sig,rg); mt=np.log10(10**tm+10**tg); x=tg-tm-usual(mt); r=1.1*rhi(tg-L3)
    lv=forecast('law',ft,tm,tg,x,DEF)+bp*x-LEAN*x+scat*rg.standard_normal(N)   # width speed before the lean
    ww=10**((lv-L150-P0)/P1+L150)*2*np.sin(np.radians(inc))*(1+n.W_50_err.values[pool]/w*rg.standard_normal(N))
    i2=inc+tilt*rg.standard_normal(N)
    mm=tm+sig*rg.standard_normal(N); gg=tg+sg*rg.standard_normal(N); mo=np.log10(10**mm+10**gg)
    k=(i2>45)&(i2<80)&(mo>9)&(mo<11.5); k0=(i2>45)&(i2<80)
    S=Sample(mm[k],gg[k],sg[k],ww[k],i2[k],pool_ms=mm[k0],pool_mg=gg[k0])
    u=sig if sig_used is None else sig_used
    return S.beta('law',ft,ems=u),S.beta('law',ft,ems=0.)
for bp,sig,su in[(0,.12,.12),(-.1,.12,.12),(0,.20,.12),(-.1,.20,.12),(0,.05,.12)]:
    o=np.array([run(bp,sig,su) for _ in range(5)]); print('planted %.2f true star error %.2f used %.2f: back %.4f +- %.4f | with no allowance %.4f'%(bp,sig,su,o[:,0].mean(),o[:,0].std()/5**.5,o[:,1].mean()),flush=True)
