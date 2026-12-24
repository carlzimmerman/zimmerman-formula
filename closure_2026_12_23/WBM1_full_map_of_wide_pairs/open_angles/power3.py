import numpy as np, sys
sys.path.insert(0,'.'); import fisher as F
rng=np.random.default_rng(3)
B='WORK/wbaudit/blind/stars_%s.npz'
def samp(s,al,k='1.6',K=12): 
    a,b=F.draw(s,al,k,K); return a,b
r=[]
for n in('near','far'):
    z=np.load(B%n); g=lambda k:z[k].astype(float); s,M,d,e=F.load(n); vc=.942*np.sqrt(M/s); gN=6.674e-11*1.989e30*M/(s*1.496e14)**2; lo=gN<1.2e-10
    a,b=samp(s,1.); v=np.hypot(a,b); sd=np.std(np.log(v)); 
    dens=lambda x:1/(2*np.sqrt(np.histogram(x,[np.median(x)-.05,np.median(x)+.05])[0][0]/len(x)/.1)**2)/np.median(x)
    k=dens(v[lo].ravel()); w=F.wfun(gN); amp=(.15*w)[lo].mean(); 
    print(n,'relative error of a median = %.2f/sqrt(N); mean boost of speeds in gN<a0 pairs %.3f'%(k,amp))
    # matched close pairs for wide pairs in (G1,G2): use U itself gN>3e-10
    m1,m2=[g('phot_g_mean_mag%d'%i)+5*np.log10(g('parallax%d'%i)/100) for i in(1,2)]; hi=np.maximum(m1,m2); lw=np.minimum(m1,m2); cl=gN>4e-10
    from scipy.spatial import cKDTree
    dd,_=cKDTree(np.c_[hi[cl],lw[cl],d[cl]/60]).query(np.c_[hi[lo],lw[lo],d[lo]/60]); print('   wide pairs with a close pair within .25 mag,15 pc:',(dd<.35).mean().round(2))
    N1,N2=lo.sum(),cl.sum(); print('   matched ratio: sigma %.3f -> %.1f sigma'%(k*np.hypot(N1**-.5,N1**-.5),amp/(k*np.hypot(N1**-.5,N1**-.5))))
    for nm,x in(('twins',abs(m1-m2)<.25),('|b|>45',abs(g('b1'))>45),('d<100',d<100),('d<150',d<150)):
        N=(lo&x).sum(); print('   ',nm,N,'-> %.1f sigma'%(amp/(k/np.sqrt(max(N,1)))))
    er=np.hypot(g('radial_velocity_error1'),g('radial_velocity_error2')); ok=np.isfinite(er)&lo
    # 3D: information on boost from line-of-sight speed alone with noise: los speed rms per axis ~ .41vc
    x=.41*vc; I=2*(x**2/(x**2+er**2+.1**2))**2; print('   line-of-sight speeds, Gaia: %.2f sigma ; with .1 km/s for every low-g pair: %.1f ; .05: %.1f'%(np.sqrt((I[ok]*(.15*w[ok])**2).sum()),*[np.sqrt((2*(x[lo]**2/(x[lo]**2+t**2))**2*(.15*w[lo])**2).sum()) for t in(.1,.05)]))
    # sign test
    print('   in/out sign test: error on share of one-way pairs %.3f'%(1/np.sqrt(lo.sum())))
    r.append((amp,k,lo.sum()))
    # galactic side etc
    x=np.cos(np.radians(g('l1')))*np.cos(np.radians(g('b1')))*d/8200; print('   outer pull varies by +-%.3f (1sd) over the sample'%np.std(x), '; height |z| sd pc',np.std(d*abs(np.sin(np.radians(g('b1'))))).round(0))
    # escape edge: expected pairs above sqrt2 in low-g
    for A in(0,1):
        f=(1+.15*A*w)[:,None]; ev=(e/vc)[:,None]; q=np.hypot(a*f+ev*rng.normal(size=a.shape),b*f+ev*rng.normal(size=a.shape)); print('   A=%d expected pairs with speed 1.2-1.41: %.1f, >1.41: %.1f in gN<a0'%(A,((q>1.2)&(q<1.4142))[lo].sum()/a.shape[1],(q>1.4142)[lo].sum()/a.shape[1]))
# wd pairs, nss-pairs
for nm,N in(('WD+MS gN<a0',172),('orbit-solved pairs if 10 per cent of 18172 at gN<a0',1817),('giants, 200 pairs',200)): print(nm,'-> %.1f sigma'%(.1/(k/np.sqrt(N)*(1.41 if 'orbit' in nm else 1))))
# 30-200 kau, tide and noise
for S in(50,100,200):
    vv=.942*np.sqrt(1.6/S); print('s',S,'vc %.3f km/s; DR4 error/vc at 200 pc G~13 %.2f; pull/a0 %.4f; s/tidal radius %.2f'%(vv,4.74e-3*200*.015*1.4/vv,6.674e-11*1.989e30*1.6/(S*1.496e14)**2/1.2e-10,S/(1.6**(1/3)*1.35*206.265)))
