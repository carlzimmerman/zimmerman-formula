# DSC2 second reader: forecasts, averaging, medians, common errors, made-up samples, words
from lib import *
from scipy.interpolate import interp1d
import warnings; warnings.filterwarnings('ignore',message='.*encountered in matmul')
G=4.30091e-6; KPC=3.0856776e19
FOOT={'canonical':9.36e-11,'alt':1.13e-10}
HAL=['count','moster','behroozi','lensing']
FC=5.41/6.41; H=0.07
_t=pd.read_csv(os.path.join(GIV,'halo_table.csv')); _n=pd.read_csv(os.path.join(GIV,'halo_counts.csv'))
LM=np.arange(9.0,15.9,0.005); LNN=np.interp(LM,_n.log10_M200,np.log(_n.dn_dlnM))
LS=np.arange(5.5,12.8,0.02)
def moster(lm):
    x=lm-11.590; return lm+np.log10(2*0.0351)-np.log10(10**(-1.376*x)+10**(0.608*x))
def behroozi(lm):
    f=lambda x:-np.log10(10**(-1.412*x)+1)+3.508*np.log10(1+np.exp(x))**0.316/(1+np.exp(np.clip(10**(-x),None,700)))
    return -1.777+11.514+f(lm-11.514)-f(0.0)
def mean_halo(rel,sig,reading):
    ms=rel(LM); out=np.empty_like(LS)
    for i,l in enumerate(LS):
        w=LNN-0.5*((l-ms)/sig)**2; w=np.exp(w-w.max())
        out[i]=np.log10((w*10**LM).sum()/w.sum()) if reading=='logmean' else (w*LM).sum()/w.sum()
    return out
def vir_to_200c(lm,c200=None):
    # Mvir (Bryan & Norman, Om=0.3, z=0, Delta_c about 101) to M200c for an NFW halo
    mu=lambda x:np.log(1+x)-x/(1+x); m2=np.arange(9,16,0.01); c=10**(0.905-0.101*(m2+np.log10(0.7)-12))
    from scipy.optimize import brentq
    lv=[]
    for a,cc in zip(m2,c):
        g=lambda x: mu(cc*x)/mu(cc)/x**3-101.1/200.; x=brentq(g,1,2.5); lv.append(a+np.log10(mu(cc*x)/mu(cc)))
    return np.interp(lm,lv,m2)
_L=[l.split('\t') for l in open(os.path.join(GIV,'mandelbaum2016_lbg_halo_mass.tsv')) if l.startswith('blue')]
LB=np.array([[float(r[1]),float(r[3])+0.05] for r in _L]); LR=np.array([[float(l.split('\t')[1]),float(l.split('\t')[3])+0.05] for l in open(os.path.join(GIV,'mandelbaum2016_lbg_halo_mass.tsv')) if l.startswith('red')])
def halo_tables(reading,opt):
    T={}
    T['moster']=mean_halo(moster,0.15,reading); T['behroozi']=mean_halo(behroozi,0.218,reading)
    if opt.get('behroozi_conv'): T['behroozi']=vir_to_200c(T['behroozi'])
    if opt.get('noscatter'):
        T['moster']=np.interp(LS,moster(LM),LM); T['behroozi']=np.interp(LS,behroozi(LM),LM)
    L=T['moster'].copy(); hi=LS>=10.24
    lb=LB if not opt.get('red') else LR
    L[hi]=np.interp(LS[hi],lb[:,0],lb[:,1])
    if opt.get('lens_smooth'): # join over 9.74-10.24 
        k=(LS>=9.74)&(LS<10.24); a=np.interp(9.74,LS,T['moster']); L[k]=a+(LB[0,1]-a)*(LS[k]-9.74)/0.5
    if opt.get('lens_fit'):   # straight weighted line through the blue points, joined where it meets moster
        e=np.array([[float(r[4]),float(r[5])] for r in _L]).mean(1); p=np.polyfit(LB[:,0]-11,LB[:,1],1,w=1/e); ln=np.polyval(p,LS-11); L=np.where(LS>=10.24,ln,T['moster'])
    T['lensing']=L
    return T
def conc(lm,kind):
    if kind=='duffy': return 10**(np.log10(5.71)-0.084*(lm-np.log10(2e12/0.7)))
    return 10**(0.905-0.101*(lm+np.log10(0.7)-12))
def mu(x): return np.log1p(x)-x/(1+x)
def logV(model,lms,lmhi,r,a0,T,dm=0.0,dc=0.0,kst=1.12,kg=1.28,concall=None):
    ms=10**lms; mg=1.33*10**lmhi
    vb2=G*(kst*ms+kg*mg)/r
    if model=='law':
        A=a0*KPC/1e6; gN=vb2/r; g=0.5*(gN+np.sqrt(gN**2+4*A*gN)); return 0.5*np.log10(g*r)
    if model=='newton': return 0.5*np.log10(vb2)
    if model=='count': lm=np.interp(np.log10(ms+mg),_t.log10_ordinary_mass,_t.log10_M200)
    else: lm=np.interp(lms,LS,T[model])
    lm=lm+dm; c=conc(lm,concall or ('duffy' if model=='count' else 'dm14'))*10**dc
    M=10**lm; R=(G*M/(100*H*H))**(1/3.); 
    return 0.5*np.log10(vb2+G*FC*M*mu(c*r/R)/mu(c)/r)
EDG=np.arange(8.5,11.751,0.25)
PR=dict(p0=-0.04558932329036851,p1=0.895835221034029,cov=np.array([[2.9805269112763405e-05,1.1860119557803634e-05],[1.1860119557803638e-05,0.0008099811110902176]]))
ALL=pd.read_pickle(os.path.join(HERE,'all.pkl')) if os.path.exists(os.path.join(HERE,'all.pkl')) else None
def select(d,o):
    i1=d.i1; i2=d.i2; it=i2 if o.get('tilt')=='atlas' else i1
    m=(d.HI==1)&(d.lq>=o.get('lq',12))&(d.Dist>o.get('Dmin',15))&(it>=o.get('imin',45))&(it<=o.get('imax',80))&(d.sga>=0)&((i1-i2).abs()<=o.get('ditilt',8))&(d.e_W50<0.2*d.W50)&d.lMs1.notna()&~d.cal
    x=d[m].copy(); x['inc']=it[m]
    return x
class Run:
    def __init__(s,reading='logmean',opt=None,extra=None,data=None):
        o=s.o=dict(opt or {}); d=(ALL if data is None else data); x=select(d,o)
        fD=o.get('fD',1.0); D=x.Dist.values*fD
        lms=x.lMs1.values+2*np.log10(D)
        if o.get('star')=='M': lms=x.logMsM.values+2*np.log10(fD)
        if o.get('star')=='T': lms=x.logMsT.values+2*np.log10(fD)
        lmhi=x.logMHI.values+2*np.log10(fD)
        lms=lms+o.get('dstar',0)+o.get('dstar_z',0)*0
        if 'fn_star' in o: lms=o['fn_star'](x,lms)
        k=np.isfinite(lms)&np.isfinite(lmhi)
        lmb=np.log10(10**lms+1.33*10**lmhi)
        k&=(lmb>=o.get('mlo',8.5))&(lmb<o.get('mhi',11.75))
        if o.get('blue'): k&=(x['g-i'].values<1.1)
        if 'fn_cut' in o: k&=np.asarray(o['fn_cut'](x,lms,lmhi))
        x=x[k]; s.x=x; s.lms=lms[k]; s.lmhi=lmhi[k]; s.lmb=lmb[k]; s.n=len(x)
        s.r=1.10*0.5*10**(0.506*s.lmhi-3.293)*o.get('fr',1.0)
        W=x.W50.values.astype(float)
        if 'fn_w' in o: W=o['fn_w'](x,W)
        wp=o.get('width',PR); s.xw=np.log10(W/(2*np.sin(np.radians(x.inc.values))))-np.log10(150)
        s.lv=np.log10(150)+wp['p0']+wp['p1']*s.xw; s.wcov=np.array(wp['cov'])
        if 'fn_v' in o: s.lv=o['fn_v'](s)
        # averaging over true star masses
        sig=o.get('sig',0.12); s.sig=sig
        if sig>0:
            s.dl=np.linspace(-3.5,3.5,29)*sig
            gr=np.arange(5,13,0.02); h=np.histogram(s.lms,np.append(gr,13.0)-0.01)[0].astype(float)
            bw=o.get('bw',0.10); kk=np.exp(-0.5*(np.arange(-30,31)*0.02/bw)**2); dens=np.convolve(h,kk/kk.sum(),'same')
            if o.get('deconv'):
                ks=np.exp(-0.5*(np.arange(-60,61)*0.02/sig)**2); ks/=ks.sum(); n=dens+1e-6; obs=dens.copy()
                for _ in range(o['deconv']): n=n*np.convolve(obs/np.maximum(np.convolve(n,ks,'same'),1e-9),ks,'same')
                dens=n
            s.w=np.exp(-0.5*(s.dl/sig)**2)[None,:]*np.interp(s.lms[:,None]+s.dl[None,:],gr,np.maximum(dens,1e-3))
            if o.get('edd')=='2d':
                g2=np.arange(6,11.6,0.05); mm=np.arange(5,13,0.05); H2=np.histogram2d(s.lms,s.lmhi,[np.append(mm,13.0)-0.025,np.append(g2,11.6)-0.025])[0]
                from scipy.ndimage import gaussian_filter
                H2=gaussian_filter(H2,[2.5,4.0]); 
                from scipy.interpolate import RegularGridInterpolator
                I=RegularGridInterpolator((mm,g2[:H2.shape[1]]),np.maximum(H2,1e-4),bounds_error=False,fill_value=1e-4)
                q=np.stack(np.broadcast_arrays(s.lms[:,None]+s.dl[None,:],s.lmhi[:,None]),-1); s.w=np.exp(-0.5*(s.dl/sig)**2)[None,:]*I(q)
            if o.get('edd')=='flat': s.w=np.exp(-0.5*(s.dl/sig)**2)[None,:]*np.ones((s.n,1))
            s.w/=s.w.sum(1,keepdims=True)
        else: s.dl=np.array([0.0]); s.w=np.ones((s.n,1))
        s.T=halo_tables(reading,o)
        s.b=np.digitize(s.lmb,EDG)-1; s.bins=[b for b in range(len(EDG)-1) if (s.b==b).sum()>=20]
        s.idx=[np.where(s.b==b)[0] for b in s.bins]; s.nb=np.array([len(i) for i in s.idx])
        s.cen=np.array([np.median(s.lmb[i]) for i in s.idx])
        s.F={}; s.D={}
        s.models=[('law','canonical'),('law','alt')]+[(h,None) for h in HAL]
        for key in s.models: s._fc(key)
    def f(s,key,da=0,db=0,dg=0,dD=0,dm=0,dc=0):
        m,ft=key; a0=FOOT[ft]*s.o.get('fa0',1.0) if ft else 0
        L=s.lms[:,None]+s.dl[None,:]; L=L+da+db*(L-10)+2*dD; H1=(s.lmhi+dg+2*dD)[:,None]; r=(s.r*10**(0.506*2*dD))[:,None]
        # a gas scale error is an error of gas mass at fixed ring
        v=logV(m,L,H1,r,a0,s.T,dm,dc,concall=s.o.get('concall'))
        return (v*s.w).sum(1)
    def _fc(s,key):
        s.F[key]=s.f(key); e=0.02; D=[]
        for nm in ('da','db','dg','dD')+(('dm','dc') if key[0] in HAL else ()):
            D.append((s.f(key,**{nm:e})-s.f(key,**{nm:-e}))/(2*e))
        s.D[key]=np.array(D)
    def med(s,y): return np.array([np.median(y[i]) for i in s.idx])
    def prior(s,key):
        p=[s.o.get('pa',0.10),s.o.get('pb',0.03),0.04,0.02]+([s.o.get('pm',0.10),s.o.get('pc',0.05)] if key[0] in HAL else [])
        return np.array(p)**2
    def setup(s,key):
        y=s.lv-s.F[key]; m=s.med(y); D=np.array([s.med(d) for d in s.D[key]])   # median of the per-galaxy derivative
        W=np.array([np.ones(len(s.bins)),s.med(s.xw)])
        res=y.copy(); se=[]
        for q,i in enumerate(s.idx):
            res[i]-=m[q]; se.append(1.2533*1.4826*np.median(np.abs(res[i]))/np.sqrt(len(i)))
        se=np.array(se); fl=s.o.get('floor',0.008)
        C=np.diag(se**2+fl**2)+(D.T*s.prior(key))@D+W.T@s.wcov@W
        return dict(y=y,m=m,D=D,W=W,res=res,se=se,Ci=np.linalg.inv(C),fl=fl)
    def go(s,nmock=40,seed=1,mocks=True,nbig=600):
        S=s.S={k:s.setup(k) for k in s.models}; out={'n':s.n,'n11':int((s.lms>11).sum()),'bins':[[float(EDG[b]),int(n)] for b,n in zip(s.bins,s.nb)],'cen':s.cen.tolist()}
        chi={k:float(S[k]['m']@S[k]['Ci']@S[k]['m']) for k in s.models}
        out['chi2']={k[0]+('_'+k[1] if k[1] else ''):v for k,v in chi.items()}
        out['med']={k[0]+('_'+k[1] if k[1] else ''):S[k]['m'].tolist() for k in s.models}; out['se']=S[('law','canonical')]['se'].tolist()
        if not mocks: 
            out['G']={ft:{h:chi[(h,None)]-chi[('law',ft)] for h in HAL} for ft in FOOT}; s.out=out; return out
        rng=np.random.default_rng(seed); 
        N=nmock+nbig; Gm={}; clm={}
        for t in s.models:
            pr=s.prior(t); Y=np.empty((N,len(s.models),len(s.bins)))
            A=rng.normal(size=(N,len(pr)))*np.sqrt(pr); P=rng.normal(size=(N,2))@np.linalg.cholesky(s.wcov).T
            for q,i in enumerate(s.idx):
                R=S[t]['res'][i].astype(np.float32); Dt=s.D[t][:,i]; xw=s.xw[i]; off=rng.normal(size=N)*S[t]['fl']*s.o.get('mockfloor',1)
                dF=[(s.F[t][i]-s.F[k][i]).astype(np.float32) for k in s.models]
                for j0 in range(0,N,100):
                    j=slice(j0,min(N,j0+100)); nj=j.stop-j.start
                    yt=R[rng.integers(0,len(i),(nj,len(i)))]+(A[j]@Dt+P[j,:1]+P[j,1:]*xw[None,:]+off[j,None]).astype(np.float32)
                    for u in range(len(s.models)): Y[j,u,q]=np.median(yt+dF[u],axis=1)
            Gm[t]={k:np.einsum('ji,ik,jk->j',Y[:,u],S[k]['Ci'],Y[:,u]) for u,k in enumerate(s.models)}
        out['foot']={}
        for ft in FOOT:
            L=('law',ft); R={}; 
            for lab,sl in (('w40',slice(0,nmock)),('big',slice(nmock,None))):
                R[lab]={}; words=[]
                for h in HAL:
                    k=(h,None); g=chi[k]-chi[L]; gh=(Gm[k][k]-Gm[k][L])[sl]; gl=(Gm[L][k]-Gm[L][L])[sl]
                    w='LAW NEARER' if (g>10 and g>np.percentile(gh,97.5)) else ('HALO NEARER' if (g<-10 and g<np.percentile(gl,2.5)) else 'CANNOT TELL'); words.append(w)
                    R[lab][h]=dict(G=g,word=w,halo_true=np.percentile(gh,[2.5,50,97.5]).tolist(),law_true=np.percentile(gl,[2.5,50,97.5]).tolist())
                R[lab]['lane']='STRAIGHT, LAW LEADS' if all(w=='LAW NEARER' for w in words) else ('BENDS, HALOS LEAD' if 'HALO NEARER' in words else 'CANNOT TELL')
                lim=np.percentile(Gm[L][L][sl],97.5); R[lab]['law']=dict(chi2=chi[L],limit=float(lim),word='FITS' if chi[L]<lim else 'DOES NOT FIT')
                R[lab]['halofit']={h:dict(chi2=chi[(h,None)],limit=float(np.percentile(Gm[(h,None)][(h,None)][sl],97.5))) for h in HAL}
            out['foot'][ft]=R
        out['G']={ft:{h:chi[(h,None)]-chi[('law',ft)] for h in HAL} for ft in FOOT}
        s.out=out; return out
def show(o,lab='w40'):
    for ft in FOOT:
        R=o['foot'][ft][lab]; print(f"  {ft:9s} {lab}: {R['lane']:20s} law chi2 {R['law']['chi2']:.1f} limit {R['law']['limit']:.1f} {R['law']['word']}")
        for h in HAL: q=R[h]; print(f"      {h:9s} G {q['G']:+7.1f}  halo true [{q['halo_true'][0]:+.0f} {q['halo_true'][1]:+.0f} {q['halo_true'][2]:+.0f}]  law true [{q['law_true'][0]:+.0f} {q['law_true'][1]:+.0f} {q['law_true'][2]:+.0f}]  {q['word']}  own chi2 {R['halofit'][h]['chi2']:.1f} lim {R['halofit'][h]['limit']:.1f}")
def table(o):
    ks=list(o['med']); print('  bin     n    se   '+' '.join(f'{k[:13]:>13s}' for k in ks))
    for i,(b,n) in enumerate(o['bins']): print(f"  {b:5.2f} {n:5d} {o['se'][i]:.4f} "+' '.join(f"{o['med'][k][i]:+13.3f}" for k in ks))
