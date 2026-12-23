from core import *
# 1. selection by hydrogen signal to noise and by width error, law true
f=pd.read_pickle('fashi.pkl'); n=load(); nn=n[~n.nb]
k=(f.snr>5)&(f.W_50>20)&(f.distance>15); lx=np.log10(f.S_bf[k]); lw=np.log10(f.W_50[k]); lr=np.log10(f.rms[k]); b=huber(np.c_[np.ones(k.sum()),lx-3,lw-2.3,lr],np.log10(f.snr[k]).values)[0]; print('log S/N = %.2f %+.2f log flux %+.2f log width %+.2f log noise'%tuple(b))
b2=huber(np.c_[np.ones(k.sum()),np.log10(f.snr[k]),lw-2.3],np.log10(f.W_50_err[k].clip(.05)/f.W_50[k]).values)[0]; print('log(width err/width) = %.2f %+.2f log S/N %+.2f log width'%tuple(b2))
rg=np.random.default_rng(2)
def mock(bp,N=120000,rate=1.0,sc=.06,hisel=True):
    # parent: star masses and gas share from the relation at distance below 80 Mpc (nearly complete), volume-filling distances
    lo=nn[(nn.distance<90)&(nn.mt>8.6)]; i=rg.integers(0,len(lo),N); tm=lo.ms.values[i]+.08*rg.standard_normal(N); tg=lo.mg.values[i]-.10+.15*rg.standard_normal(N)
    D=350*rg.random(N)**(1/3); D[D<15]=20; mt=np.log10(10**tm+10**tg); x=tg-tm-usual(mt); inc=np.degrees(np.arccos(rg.random(N))); r=1.1*rhi(tg-L3)
    lv=forecast('law','canonical',tm,tg,x,DEF)+bp*x-LEAN*x+sc*rg.standard_normal(N); w=10**((lv-L150-P0)/P1+L150)*2*np.sin(np.radians(inc))
    S_=10**(tg-L3-np.log10(2.356e5)-2*np.log10(D))*1e3; rms=10**rg.choice(lr.values,N); snr=10**(b@np.c_[np.ones(N),np.log10(S_)-3,np.log10(w)-2.3,np.log10(rms)].T+.05*rg.standard_normal(N)); we=10**(b2@np.c_[np.ones(N),np.log10(snr),np.log10(w)-2.3].T)
    mm=tm+.12*rg.standard_normal(N); gg=tg+.066*rg.standard_normal(N); i2=inc+3*rg.standard_normal(N); mo=np.log10(10**mm+10**gg)
    s0=(i2>45)&(i2<80)&((snr>15)&(we<.1) if hisel else np.ones(N,bool)); s1=s0&(mo>9)&(mo<11.5)
    idx=np.where(s1)[0]; idx=idx[:9000]; id0=np.where(s0)[0][:9500]
    S=Sample(mm[idx],gg[idx],np.full(len(idx),.066),(w*(1+we*rg.standard_normal(N)))[idx],i2[idx],pool_ms=mm[id0],pool_mg=gg[id0])
    xo=gg-mm-usual(mo); return S.beta('law','canonical'),len(idx),np.corrcoef(np.log10(D[idx]),xo[idx])[0,1],np.std(xo[idx])
for h in(True,False):
    o=np.array([mock(0.,hisel=h) for _ in range(4)]); print('law true, hydrogen selection %s: beta back %.4f +- %.4f; n %d, corr(distance, gas share) %.2f, spread %.2f'%(h,o[:,0].mean(),o[:,0].std()/2,o[0,1],o[:,2].mean(),o[:,3].mean()),flush=True)
x=n.mg-n.ms-usual(n.mt); q=main_cut(n); print('real sample: corr(distance, gas share) %.2f'%np.corrcoef(np.log10(n.distance[q]),x[q])[0,1])
# 2. independent star masses on ALFALFA discs
d=pd.read_pickle('alfalfa.pkl'); 
for col in('ms','logMsM','logMsT'):
    t=d[np.isfinite(d[col])]; a=t[col]; mt=np.log10(10**a+10**t.mg); m=((mt>9)&(mt<11.5)).values; sg=np.hypot(t.e_logMHI,.05).values
    S=Sample(a.values[m],t.mg.values[m],sg[m],t.W50.values[m],t.inc.values[m],pool_ms=a.values,pool_mg=t.mg.values,p0=-.046,p1=.896)
    x=t.mg-t.ms-usual(t.mt); dd=(t[col]-t.ms).values; k=np.abs(dd-np.median(dd))<.5; A,_=design(t.mt.values[k],x.values[k]); print('ALFALFA with %-7s n %d beta %.4f (alt %.4f) ; star mass minus ours: median %.3f, on gas share at one mass %.3f'%(col,m.sum(),S.beta('law','canonical'),S.beta('law','alt'),np.median(dd),huber(A,dd[k])[0][-1] if col!='ms' else 0),flush=True)
# 3. cleaned sample
q=main_cut(n); a=n[q]; pool=nn
S=Sample(a.ms,a.mg,np.hypot(a.mass_err,.05),a.W_50,a.s_inc,pool_ms=pool.ms,pool_mg=pool.mg)
b_,mt,x,y,A,bb,r,sc=S.beta('law','canonical',full=True)
for lab,k in(('known redshift, match <1 arcmin, |x|<0.8',(a.knownz&(a.sep<1)).values&(np.abs(x)<.8)),('also D26>0.6 arcmin',(a.knownz&(a.sep<1)&(a.s_d26>.6)).values&(np.abs(x)<.8)),('|x|<0.8',np.abs(x)<.8),('residual within 0.2 dex',np.abs(y)<.25)):
    print('clean: %-45s n %d beta %.4f'%(lab,k.sum(),huber(design(mt[k],x[k])[0],y[k])[0][-1]))
xs=np.percentile(x,[2,10,30,50,70,90,98]); print('shape: median miss in bins of gas share:'); e=np.r_[-9,-.7,-.5,-.35,-.2,-.05,.1,.25,.4,.6,9]
for i in range(len(e)-1):
    k=(x>=e[i])&(x<e[i+1]); print('   %5.2f..%5.2f n %4d mean x %.2f miss %.4f +- %.4f'%(e[i],e[i+1],k.sum(),x[k].mean(),np.median(y[k]),1.25*np.std(np.clip(y[k],-.3,.3))/k.sum()**.5))
