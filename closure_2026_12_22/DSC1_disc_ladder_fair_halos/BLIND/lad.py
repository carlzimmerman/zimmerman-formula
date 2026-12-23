# DSC1 blind second reader: own library. Units kpc, km/s, Msun.
import numpy as np, pandas as pd, os, re, json
from scipy.special import iv, kv, ellipk, ellipe
B='BLIND_FOLDER/'; GV=B+'given/'; WK=B+'work/'
G=4.30091e-6; KPC=3.0856776e19
A0={'canonical':9.36e-11*KPC/1e6,'alt':1.13e-10*KPC/1e6}
FC=5.41/6.41
RHOC=3*(70e-3)**2/(8*np.pi*G)      # H0=70 km/s/Mpc -> per kpc
YD,YB=0.5,0.7; HE=1.33
# ---------- gravity of ordinary matter
def v2_expdisc(M,Rd,R):
    y=np.maximum(R/(2*Rd),1e-6); y=np.minimum(y,300)
    from scipy.special import ive,kve
    return 2*G*M/Rd*y*y*(ive(0,y)*kve(0,y)-ive(1,y)*kve(1,y))
def v2_profile(rs,sig,R,rmax,n=6000):
    """thin disc with Sigma(r) (Msun/pc2) linear between points, flat inside, straight to zero at rmax. sum over rings"""
    h=rmax/n; a=(np.arange(n)+0.5)*h
    k0=int(round(R/h)); R=k0*h if k0>0 else h     # observer half-way between rings -> principal value
    s=np.interp(a,np.r_[0,rs,rmax],np.r_[sig[0],sig,0.0])
    dm=2*np.pi*a*h*s*1e6
    m=4*R*a/(R+a)**2
    g=G*dm/(np.pi*R)*(ellipk(m)/(R+a)+ellipe(m)/(R-a))
    return (g.sum()*R, dm.sum())
# ---------- halos
def m_nfw(x): return np.log(1+x)-x/(1+x)
def c_duffy(lM): return 5.71*(10**lM/(2e12/0.7))**-0.084
def c_dm14(lM): return 10**(0.905-0.101*np.log10(10**lM*0.7/1e12))
def r200(lM): return (3*10**lM/(4*np.pi*200*RHOC))**(1/3.)
def v2_halo(lM,c,R,fc=FC):
    x=R*c/r200(lM); return G*fc*10**lM*m_nfw(x)/m_nfw(c)/R
T=np.loadtxt(GV+'halo_table.csv',delimiter=',',skiprows=1)
def lM_count(lMb): 
    return np.interp(lMb,T[:,0],T[:,1])
HC=np.loadtxt(GV+'halo_counts.csv',delimiter=',',skiprows=1)
def ms_moster(lM):
    M1,N,b,g=11.590,0.0351,1.376,0.608
    x=lM-M1; return lM+np.log10(2*N/(10**(-b*x)+10**(g*x)))
def ms_behroozi(lM):
    e,M1,al,de,ga=-1.777,11.514,-1.412,3.508,0.316
    f=lambda x:-np.log10(10**(al*x)+1)+de*(np.log10(1+np.exp(x)))**ga/(1+np.exp(np.minimum(10**(-x),700)))
    return e+M1+f(lM-M1)-f(0.0)
def mean_halo(rel,sc,mode='mean'):
    """table log Mstar -> log halo mass: mean of M (mode mean), mean of log M (mode log), or relation turned round (mode inv)"""
    lM=np.arange(9.0,15.9,0.005); n=10**np.interp(lM,HC[:,0],np.log10(HC[:,1]))
    ms=rel(lM); g=np.arange(6.0,12.6,0.01); out=[]
    if mode=='inv': 
        return g,np.interp(g,ms,lM)
    for s in g:
        w=n*np.exp(-0.5*((s-ms)/sc)**2); W=w.sum()
        if W<=0: out.append(np.nan); continue
        out.append(np.log10((w*10**lM).sum()/W) if mode=='mean' else (w*lM).sum()/W)
    return g,np.array(out)
_mb={}
for mode in('mean','log','inv'):
    _mb['moster',mode]=mean_halo(ms_moster,0.15,mode); _mb['behroozi',mode]=mean_halo(ms_behroozi,0.218,mode)
def lM_rel(name,mode,ls): 
    g,v=_mb[name,mode]; return np.interp(ls,g,v)
_md=[l.split('\t') for l in open(GV+'mandelbaum2016_lbg_halo_mass.tsv') if l.startswith('blue')]
MBs=np.array([float(r[1]) for r in _md]); MBh=np.array([float(r[3]) for r in _md])+0.05
def lM_lens(ls,mode='mean'):
    hi=np.interp(ls,MBs,MBh); hi=np.where(ls>MBs[-1],MBh[-1],hi)
    return np.where(ls<10.24,lM_rel('moster',mode,ls),hi)
# ---------- samples
def viz(f):
    L=[l.rstrip('\n') for l in open(f) if not l.startswith('#') and l.strip()]
    return pd.DataFrame([[c.strip() for c in l.split('\t')] for l in L[3:]],columns=L[0].split('\t'))
def num(s): return pd.to_numeric(s,errors='coerce')
def load_S(qmax=2,imin=40,imax=80):
    rows=[]; on=False; txt=open(GV+'SPARC_Lelli2016c.mrt').read().split('\n')
    last=max(i for i,l in enumerate(txt) if l.startswith('-----'))
    for l in txt[last+1:]:
        if not l.strip(): continue
        t=l.split(); n=t[0]
        q=dict(name=n,T=int(t[1]),D=float(t[2]),eD=float(t[3]),fD=int(t[4]),inc=float(t[5]),einc=float(t[6]),L=float(t[7])*1e9,Rd=float(t[11]),MHI=float(t[13])*1e9,Vf=float(t[15]),Q=int(t[17]))
        d=np.loadtxt(GV+'sparc_data/%s_rotmod.dat'%n); d=np.atleast_2d(d); d=d[d[:,1]>0]
        r=d[-1]; sg=lambda v:v*abs(v)
        q.update(R=r[0],V=r[1],eV=r[2],b_gas=sg(r[3]),b_disc=YD*sg(r[4]),b_bul=YB*sg(r[5]),npt=len(d))
        # bulge light from the rotmod table not needed: star mass = 0.5 L
        q.update(ms=0.5*q['L'],mg=HE*q['MHI'])
        q['v3']=[float(x) for x in d[-3:,1]]
        rows.append(q)
    a=pd.DataFrame(rows); a['rung']='S'; a['f_dist']=a.eD/a.D/np.log(10)
    n0=len(a); a=a[(a.Q<=qmax)&(a.inc>=imin)&(a.inc<=imax)].reset_index(drop=True)
    return a
LJ=json.load(open(GV+'apf1_light.json'))
def load_P(imin=50,imax=75,agree=10,dscale=1.0,verbose=False,ring=-1):
    g=viz(GV+'galaxies.tsv'); k=viz(GV+'kinem.tsv'); d=viz(GV+'density.tsv')
    s=pd.read_csv(WK+'sga_near.csv'); cnt={}
    for c in g.columns:
        if c not in('AWES','AName1','AName2','overview'): g[c]=num(g[c])
    for t in(k,d):
        for c in t.columns:
            if c!='AWES': t[c]=num(t[c])
    kg=dict(list(k.groupby('AWES'))); dg=dict(list(d.groupby('AWES'))); sg=dict(list(s.groupby('AWES')))
    rows=[]; C=cnt
    def drop(x): C[x]=C.get(x,0)+1
    for q in g.itertuples(index=False):
        q=q._asdict() if hasattr(q,'_asdict') else q
        rec=dict(zip(g.columns,q.values()))
        n=rec['AWES']
        if rec['AccepFlag'] not in(1,2): drop('flag');continue
        if rec['Inter']==1: drop('interacting');continue
        inc=rec['IncKin']
        if not(imin<=inc<=imax): drop('tilt');continue
        kk=kg.get(n)
        if kk is None or len(kk)<3: drop('rings<3');continue
        D=rec['Dcf4-1']
        if not D>0: drop('no distance');continue
        if any(abs(np.log10(rec[c]/D))>0.1 for c in('Dcf4-2','Dcf4-3') if rec[c]>0): drop('second distance');continue
        m=sg.get(n)
        if m is None: drop('not in atlas');continue
        cz=299792.458*m.z_leda; ok=(m.sep<np.maximum(20,m.d26*60/4))
        if not ok.any(): drop('not in atlas');continue
        ok&=(m.z_leda>0)&(abs(cz-rec['Vsyskin'])<600)
        if not ok.any(): drop('redshift');continue
        m=m[ok]; m=m[(m.g_mag_sb26>0)&(m.r_mag_sb26>0)]
        if not len(m): drop('no light');continue
        m=m.sort_values('sep').iloc[0]
        c2=(m.ba**2-0.04)/0.96; ip=np.degrees(np.arccos(np.sqrt(np.clip(c2,0,1))))
        if agree is not None and abs(ip-inc)>agree: drop('tilts disagree');continue
        gm=m.g_mag_sb26-3.214*m.ebv; rm=m.r_mag_sb26-2.165*m.ebv
        fl=10**(0.4*(22.5-rm)); D=D*dscale
        Ls=10**(LJ['fr']['c0']+np.log10(fl)+LJ['fr']['c1']*(gm-rm-0.6))*D*D
        kk=kk.sort_values('rad-arcsec'); o=kk.iloc[ring]; kpc=D*1e3/206264.8
        dd=dg[n].sort_values('rad-arcsec'); rs=dd['rad-arcsec'].values; sig=np.maximum(dd['SigmaHI'].values,0)
        dr=(rs[-1]-rs[-2]) if len(rs)>1 else rs[-1]
        bg,mgp=v2_profile(rs*kpc,sig*HE,o['rad-arcsec']*kpc,(max(rs[-1],o['rad-arcsec'])+dr)*kpc)
        Rd=LJ['size']['k']*m.r_sma50*kpc; ms=0.5*Ls; R=o['rad-arcsec']*kpc
        rows.append(dict(name=n,alt=rec['AName1'],alt2=rec['AName2'],D=D,eD=rec['e_Dcf4-1']*dscale,inc=inc,ip=ip,flag=rec['AccepFlag'],nr=len(kk),Nres=rec['Nres'],
            R=R,V=o['Vcirc'],eV=o['e_Vcirc'],Vrot=o['Vrot'],b_gas=bg,b_disc=v2_expdisc(ms,Rd,R),b_bul=0.0,ms=ms,mg=HE*rec['MHI']*1e9*dscale**2,mgp=mgp,Rd=Rd,gr=gm-rm,L=Ls,
            V1=kk['Vcirc'].iloc[-2],bmaj=rec['bmaj']*kpc,sepn=m.sep,edge=rec['EdgeOn']))
    a=pd.DataFrame(rows); a['rung']='P'; a['f_dist']=a.eD/a.D/np.log(10)
    if verbose: print('P dropped:',cnt,'kept',len(a))
    return a
def rtsv(f):
    L=[l.rstrip('\n').split('\t') for l in open(f) if not l.startswith('#') and l.strip()]
    d=pd.DataFrame(L[1:],columns=L[0])
    for c in d.columns:
        if c not in('name','alt_name','objID','hi_src'): d[c]=num(d[c])
    return d
def key(n): return re.sub(r'\.\d+','',re.sub(r'^(2MASX|SDSS)\s*','',n)).strip()
def load_A(imin=40,imax=80,verbose=False):
    t=rtsv(GV+'diteodoro2021_table1.tsv'); o=rtsv(GV+'ogle2019_super_spirals.tsv'); b=rtsv(GV+'simard2011_ogle_bulge_disc.tsv')
    for x in(t,o,b): x['key']=[key(n) for n in x.name]
    m=t.merge(o,on='key',suffixes=('','_o')).merge(b,on='key',suffixes=('','_s'))
    if verbose: print('A: DT21',len(t),'Ogle',len(o),'both',len(m), 'missing', sorted(set(o.key)-set(t.key)))
    ms=10**m.logMs*(0.5+0.2*m.BT_r)/0.6; mg=10**m.logMgas; R=m.r_kpc.values
    msb=10**m.logMs*0.7*m.BT_r/0.6; msd=10**m.logMs*0.5*(1-m.BT_r)/0.6
    a=pd.DataFrame(dict(name=m.key,D=299792.458*m.z/70,inc=m.i_deg,R=R,V=m.Vflat,eV=m.dVflat,vmax=m.vmax,dvmax=m.dvmax,ms=ms,mg=mg,Rd=m.Rd_kpc,
        b_gas=v2_expdisc(mg.values,m.Rd_kpc.values,R),b_disc=v2_expdisc(msd.values,m.Rd_kpc.values,R),b_bul=G*msb.values/R,BT=m.BT_r,i_o=m.i_deg_o,D25=m.D25_kpc,ul=m.ul))
    a['rung']='A'; a['f_dist']=0.01
    return a[(a.inc>=imin)&(a.inc<=imax)].reset_index(drop=True)
def load_G(drop_dup=False):
    s=rtsv(GV+'diteodoro2023_massive_spirals.tsv'); r=rtsv(GV+'diteodoro2023_hi_rotation_curves.tsv')
    rows=[]
    for q in s.itertuples():
        if q.flag_uncertain==1 or q.name=='UGC02885': continue
        c=r[r.name==q.name].iloc[-1]; ms=10**q.logMs_W1*0.58/0.6; mg=10**q.logMgas
        rows.append(dict(name=q.name,D=q.D_Mpc,inc=np.nan,R=c.R_kpc,V=c.V_kms,eV=c.dV_kms,ms=ms,mg=mg,b_gas=G*mg/c.R_kpc,b_disc=G*ms/c.R_kpc,b_bul=0.,f_dist=q.dD/q.D_Mpc/np.log(10)))
    a=pd.DataFrame(rows); a['rung']='G'; return a
# ---------- error budget per galaxy (dex)
def budget(a,sst=0.15,sgas=0.05,ditilt=5.0,vfloor=3.3,use_listed_tilt=False):
    a=a.copy(); n=len(a)
    a['s_st']=np.where(np.isin(a.rung,['A','G']),0.15,sst); a['s_gas']=np.where(np.isin(a.rung,['A','G']),0.20,sgas)
    di=np.where(np.isin(a.rung,['A']),4.0,ditilt)
    if use_listed_tilt and 'einc' in a: di=np.where(a.rung=='S',a.einc,di)
    a['s_tilt']=np.where(a.rung=='G',0.0,np.radians(di)/np.tan(np.radians(a.inc.fillna(60)))/np.log(10))
    a['s_v']=np.maximum(a.eV,vfloor)/a.V/np.log(10)
    return a
# ---------- models: log10 V predicted for shifts (dex) in star mass, gas, distance, halo mass, concentration
MODELS=['law','count','moster','behroozi','lensing']
class Model:
    def __init__(s,name,a0=None,conc='std',mode='mean',shift=0.0,slope=0.0,dc=0.0,extra=None):
        s.name=name;s.a0=a0;s.conc=conc;s.mode=mode;s.shift=shift;s.slope=slope;s.dc=dc;s.extra=extra
    def lmh(s,ms,mg):
        ls=np.log10(ms)
        if s.name=='count': l=lM_count(np.log10(ms+mg)); 
        elif s.name=='lensing': l=lM_lens(ls,s.mode)
        else: l=lM_rel(s.name,s.mode,ls)
        return l+s.shift+s.slope*(np.log10(ms+mg)-10.5)
    def cc(s,lM):
        d=(s.name=='count') if s.conc=='std' else (s.conc=='duffy')
        return (c_duffy(lM) if d else c_dm14(lM))*10**s.dc
    def logV(s,a,st=0.,ga=0.,di=0.,hm=0.,hc=0.):
        D=10**np.asarray(di); fs=10**np.asarray(st); fg=10**np.asarray(ga)
        # mass ~ D^2, radius ~ D: V^2 ~ D
        b=(a.b_gas.values*fg+(a.b_disc.values+a.b_bul.values)*fs)*D; R=a.R.values*D
        b=np.maximum(b,1e-3)
        if s.name=='law':
            return 0.5*np.log10(0.5*(b+np.sqrt(b*b+4*s.a0*R*b)))
        ms=a.ms.values*fs*D*D; mg=a.mg.values*fg*D*D
        lM=s.lmh(ms,mg)+hm; c=s.cc(lM)*10**np.asarray(hc)
        return 0.5*np.log10(b+v2_halo(lM,c,R))
    def deriv(s,a,h=0.02):
        f0=s.logV(a); d={}
        for k in('st','ga','di','hm','hc'):
            if s.name=='law' and k in('hm','hc'): continue
            d[k]=(s.logV(a,**{k:h})-s.logV(a,**{k:-h}))/(2*h)
        return f0,d
PRI=dict(st=0.10,ga=0.04,di=0.02,rung=0.05,hm=0.10,hc=0.05)
class Fit:
    """y=log(Vobs/Vmodel); shared scales linear with priors; own scatter per rung; minus twice log likelihood (profile)"""
    def __init__(s,a,M,pri=PRI,one_scatter=False,law_free=None,margin=False,sc_fix=None,free_int=False):
        s.a=a;s.M=M;s.f0,s.d=M.deriv(a); s.lv=np.log10(a.V.values); s.y=s.lv-s.f0
        s.s2=a.s_v.values**2+a.s_tilt.values**2+(s.d['st']*a.s_st.values)**2+(s.d['ga']*a.s_gas.values)**2+(s.d['di']*a.f_dist.values)**2
        s.rungs=list(dict.fromkeys(a.rung)); s.idx=np.array([s.rungs.index(r) for r in a.rung])
        X=[s.d['st'],s.d['ga'],s.d['di']]; P=[pri['st'],pri['ga'],pri['di']]
        for j in range(len(s.rungs)): X.append(np.where(s.idx==j,s.d['st'],0)); P.append(pri['rung'])
        if M.name!='law':
            X+= [s.d['hm'],s.d['hc']]; P+=[pri['hm'],pri['hc']]
        s.X=np.array(X).T; s.P=np.array(P); s.one=one_scatter; s.margin=margin
        s.grid=np.r_[np.linspace(0,0.12,49),np.linspace(0.125,0.3,15)]
    def chi(s,y,sc):
        w=1/(s.s2+sc[s.idx]**2); XtW=s.X.T*w; A=XtW@s.X+np.diag(1/s.P**2); b=XtW@y
        th=np.linalg.solve(A,b); r=y-s.X@th
        L=(w*r*r).sum()-np.log(w).sum()+len(y)*np.log(2*np.pi)+(th**2/s.P**2).sum()
        if s.margin: L+=np.linalg.slogdet(A)[1]+2*np.log(s.P).sum()
        return L,th
    def fit(s,y=None,sc0=None,it=3):
        y=s.y if y is None else y; nr=len(s.rungs)
        sc=np.full(nr,0.04) if sc0 is None else np.array(sc0,float)
        if s.one:
            v=[s.chi(y,np.full(nr,g))[0] for g in s.grid]; g=s.grid[int(np.argmin(v))]; g=s._ref(lambda q:s.chi(y,np.full(nr,q))[0],g); sc=np.full(nr,g)
        else:
            for _ in range(it):
                old=sc.copy()
                for j in range(nr):
                    def f(q): t=sc.copy();t[j]=q;return s.chi(y,t)[0]
                    if _==0: v=[f(g) for g in s.grid[::4]]; g=s.grid[::4][int(np.argmin(v))]
                    else: g=sc[j]
                    sc[j]=s._ref(f,g)
                if np.abs(sc-old).max()<1e-4: break
        L,th=s.chi(y,sc); return dict(L=L,th=th,sc=sc)
    def _ref(s,f,g):
        from scipy.optimize import minimize_scalar
        r=minimize_scalar(f,bounds=(max(0,g-0.015),g+0.03),method='bounded',options=dict(xatol=2e-4))
        return r.x if r.fun<=f(0.0) else 0.0
    def rungs_table(s,res,y=None):
        """mean miss as it stands, with chance and shared scales in its error"""
        y=s.y if y is None else y; o={}
        for j,r in enumerate(s.rungs):
            k=s.idx==j; w=1/(s.s2[k]+res['sc'][j]**2); W=w.sum(); m=(w*y[k]).sum()/W
            xb=(w[:,None]*s.X[k]).sum(0)/W; e=np.sqrt(1/W+((xb*s.P)**2).sum())
            z=abs(m)/e; o[r]=dict(n=int(k.sum()),miss=round(m,4),err=round(e,4),chance=round(1/np.sqrt(W),4),z=round(m/e,2),own=round(float(res['sc'][j]),4),rms=round(float(np.std(y[k])),4),word='HOLDS' if z<=2 else('BREAKS' if z>3 else'STRAINED'))
        return o
    def draw(s,rng,sc):
        """made-up log speed minus this model at the listed masses"""
        th=rng.normal(size=len(s.P))*s.P
        return s.X@th+rng.normal(size=len(s.y))*np.sqrt(s.s2+sc[s.idx]**2)
def mk(name,foot,**k): return Model(name,a0=A0[foot],**k) if name=='law' else Model(name,**k)
def ladders(a,ML,MH,n=40,seed=1,**k):
    """G for law-true and halo-true made-up ladders, with the real own scatters"""
    L=Fit(a,ML,**k); H=Fit(a,MH,**k); rl=L.fit(); rh=H.fit(); Gr=rh['L']-rl['L']; rng=np.random.default_rng(seed); out={}
    for truth,F,r in(('law',L,rl),('halo',H,rh)):
        g=[]
        for _ in range(n):
            lv=F.f0+F.draw(rng,r['sc']); g.append(H.fit(lv-H.f0,r['sc'])['L']-L.fit(lv-L.f0,r['sc'])['L'])
        out[truth]=np.array(g)
    hi=np.quantile(out['halo'],0.975); lo=np.quantile(out['law'],0.025)
    w='LAW NEARER' if Gr>10 and Gr>hi else('HALO NEARER' if Gr<-10 and Gr<lo else'CANNOT TELL')
    return Gr,hi,lo,w,rl,rh,L,H,out
def lane(ws): return 'LAW LEADS' if all(w=='LAW NEARER' for w in ws) else('HALOS LEAD' if any(w=='HALO NEARER' for w in ws) else'DISCS CANNOT TELL')
