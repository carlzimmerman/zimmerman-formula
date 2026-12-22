import sys, pickle, time
from lib import *
SN=list(SAMP); X=np.array([10.74,11.04,11.38]*3)
def sky_run(rmin=30,rmax=300,col=None,**kw):
    H=np.zeros((201,9,NB)); N=np.zeros((201,9)); A=np.zeros((201,9,5)); nh=np.zeros(9)
    for sa in SN:
        d=sky(sa,**kw); c=d['c'].copy()
        if col is not None: c=np.where(d['q']==col,c,-1)
        pc=c[d['I']]; k=(d['R']>=rmin)&(d['R']<rmax)&(pc>=0)
        H+=hists(d['dv'][k],d['w'][k],pc[k],d['I'][k],d['mult'],9)
        Nh=np.array([np.bincount(c[c>=0],m[c>=0],9) for m in d['mult']]); nh+=Nh[0]; Nh=np.maximum(Nh,1e-9)
        N+=company(d['R'],d['w'],pc,d['I'],d['mult'],Nh,9)
        for i in range(5): A[:,:,i]+=company(d['R'],d['w'],pc,d['I'],d['mult'],Nh,9,ANN[i],ANN[i+1])
    s,sh=fitall(H); return dict(y=np.log(s),N=N,A=A,nh=nh,sh=sh[0],np=H[0].sum(1))
def sim_run(S,M,rmin=30,rmax=300,colour=None,want=None,keep=None,hw=None):
    """colour[sa]: int8 (nrun,ngal) 1 blue 0 red; keep[sa]: weight of each pair; hw[sa]: weight of a host by star mass (function)"""
    B=len(M); H=np.zeros((B,9,NB)); N=np.zeros((B,9)); A=np.zeros((B,9,5)); nh=np.zeros(9)
    for sa in SN:
        d=S.data[sa]; c=d['c']; hc=d['hc']; w=np.ones(len(c)) if keep is None else keep[sa].astype(float); wh=np.ones(len(hc))
        if hw is not None: w=w*hw[sa](S.lmD[sa][d['I']]); wh=hw[sa](S.lmD[sa][d['hid']])
        if colour is not None:
            c=np.where(colour[sa][d['run'],d['I']]==want,c,-1); hc=np.where(colour[sa][d['hrun'],d['hid']]==want,hc,-1)
        k=(d['R']>=rmin)&(d['R']<rmax)&(c>=0)&(w>0)
        H+=hists(d['dv'][k],w[k],c[k],d['I'][k],M,9)
        q=hc>=0; Nh=np.array([np.bincount(hc[q],wh[q]*m[d['hid'][q]],9) for m in M]); nh+=Nh[0]; Nh=np.maximum(Nh,1e-9)
        N+=company(d['R'],w,c,d['I'],M,Nh,9)
        for i in range(5): A[:,:,i]+=company(d['R'],w,c,d['I'],M,Nh,9,ANN[i],ANN[i+1])
    s,sh=fitall(H); return dict(y=np.log(s),N=N,A=A,nh=nh,sh=sh[0],np=H[0].sum(1))
def blue_frac(sa,margin=.15):
    d=sky(sa,margin=margin,B=0); e=np.array([10.55,10.65,10.75,10.85,10.95,11.05,11.15,11.25,11.35,11.45,11.55,11.75]); k=d['iso']
    n=np.histogram(d['lm'][k],e)[0]; b=np.histogram(d['lm'][k&~d['q']],e)[0]; return (e[1:]+e[:-1])/2,b/n
def colours(S,how,m=0.,seed=0):
    out={}
    for si,sa in enumerate(SN):
        d=S.data[sa]; L=S.lmD[sa]; xb,fb=blue_frac(sa,S.margin); col=np.full((S.nrun,S.n),-1,'i1'); rng=np.random.default_rng([seed,si,int(100*m)])
        for r in range(S.nrun):
            h=d['hid'][d['hrun']==r]; b=np.floor(L[h]/.05).astype(int); key=(S.mh[h] if how=='link' else -S.ssfr[h])+1e-6*rng.normal(size=len(h))
            o=np.lexsort((key,b)); bs=b[o]; st=np.r_[0,np.where(np.diff(bs))[0]+1]; cnt=np.diff(np.r_[st,len(o)]); rk=np.empty(len(h)); rk[o]=np.arange(len(h))-np.repeat(st,cnt)+.5
            nn=np.empty(len(h)); nn[o]=np.repeat(cnt,cnt); u=rk/nn
            if how=='link':
                from scipy.special import ndtri
                lab=-m*ndtri(u)+np.sqrt(1-m*m)*rng.normal(size=len(h))
                o=np.lexsort((-lab,b)); rk[o]=np.arange(len(h))-np.repeat(st,cnt)+.5; u=rk/nn
            col[r,h]=(u<np.interp(L[h],xb,fb)).astype('i1')
        out[sa]=col
    return out
def show(name,a,b,full=True):
    r=combine(a['y'],b['y']); per=[combine(a['y'][:,3*i:3*i+3],b['y'][:,3*i:3*i+3]) for i in range(3)]
    G=np.c_[np.ones(9),X-11]; W=np.linalg.inv(r['C']); V=np.linalg.inv(G.T@W@G); p=V@G.T@W@r['y']; e=np.sqrt(np.diag(V))
    bym=[combine(a['y'][:,i::3],b['y'][:,i::3]) for i in range(3)]
    print(f"\n[{name}] f_all {r['f']:.3f} +- {r['ef']:.3f} (chi2 {r['chi']:.1f}/8; plain mean {r['plain']:.3f} +- {r['eplain']:.3f}; variance-weighted {r['diag']:.3f})  -> {word(r['f'],r['ef'])}")
    print('   by sample '+'  '.join(f"{s} {q['f']:.3f}+-{q['ef']:.3f}" for s,q in zip(SN,per))+'   by star mass '+'  '.join(f"{q['f']:.3f}+-{q['ef']:.3f}" for q in bym)+f"   trend 2 dln(speed)/dlogM* = {2*p[1]:+.3f} +- {2*e[1]:.3f} ({p[1]/e[1]:+.1f} err)")
    if full:
        se=np.sqrt(np.diag(r['C']))
        print('   class            f      err  | sigma sky  sim | err sky  sim (ln) | company sky  err  sim | hosts sky  pairs sky | gauss share sky sim')
        for i in range(9): print(f"   {NAMES[i]:16s} {np.exp(2*r['y'][i]):.3f}  {2*se[i]*np.exp(2*r['y'][i]):.3f} | {np.exp(a['y'][0,i]):6.1f} {np.exp(b['y'][0,i]):6.1f} | {a['y'][1:,i].std():.3f} {b['y'][1:,i].std():.3f} | {a['N'][0,i]:.3f} {a['N'][1:,i].std():.3f} {b['N'][0,i]:.3f} | {a['nh'][i]:6.0f} {a['np'][i]:6.0f} | {a['sh'][i]:.2f} {b['sh'][i]:.2f}")
    sys.stdout.flush(); return r
if __name__=='__main__':
    np.set_printoptions(precision=3,suppress=True,linewidth=170)
    area=float(sys.argv[1]); t=time.time(); S=Sim(area); M=S.mult(40)
    print(f'=================== AREA {area:.0f}  limits on the simulation scale (companions, 10.3, 10.6): ',{k:np.round(v,3).tolist() for k,v in S.lim.items()})
    sk=sky_run(); sb=sky_run(col=False); sr=sky_run(col=True); base=sim_run(S,M); 
    res=show('2. ALL GALAXIES, equal star mass',sk,base)
    print('\n1. CHECK: thin companions of red simulated hosts by the sky/simulation shares')
    ms=[0,.15,.3,.45,.6,.75,.9]; SB={};SR={};COL={}
    for m in ms+['sfr']:
        cs=[colours(S,'link',m,sd) if m!='sfr' else colours(S,'sfr') for sd in range(1)]; COL[m]=cs[0]
        SB[m]=sim_run(S,M,colour=COL[m],want=1); SR[m]=sim_run(S,M,colour=COL[m],want=0)
    # strength from company
    ln=lambda a,b:np.log(np.maximum(a['N'],1e-4)/np.maximum(b['N'],1e-4))
    Rs=ln(sb,sr); Rm=np.array([ln(SB[m],SR[m])[0] for m in ms]); Vr=Rs[1:].var(0)+ln(SB[.45],SR[.45])[1:].var(0)
    mg=np.linspace(0,.95,96); cf=np.array([np.polyfit(ms,Rm[:,i],3) for i in range(9)]); Rg=np.array([np.polyval(cf[i],mg) for i in range(9)]).T
    ch=((Rs[0]-Rg)**2/Vr).sum(1); mb=mg[ch.argmin()]; ok=mg[ch<ch.min()+1]
    print('   ln company blue/red: sky',Rs[0],'err',np.sqrt(Vr)); 
    for i,m in enumerate(ms): print(f'     link {m}',Rm[i])
    print('     own sfr ',ln(SB['sfr'],SR['sfr'])[0]); print(f'   strength that gives the sky ratio of company: {mb:.2f} [{ok[0]:.2f},{ok[-1]:.2f}] chi2 {ch.min():.1f}/8')
    near=min(ms,key=lambda m:abs(m-mb))
    for lab in (near,'sfr'):
        sh=sr['A'][0]/SR[lab]['A'][0]; shb=sb['A'][0]/SB[lab]['A'][0]
        print(f'   colour of the simulation: {lab}.  shares sky/simulation, red hosts, annuli 30-60-100-150-250-500 (rows = classes)'); print(np.c_[sh,np.full(9,np.nan),shb])
        for how in ('associated only (3D < 1 Mpc)','every pair in the annulus','associated, most stripped first'):
            keep={}
            for si,sa in enumerate(SN):
                d=S.data[sa]; red=COL[lab][sa][d['run'],d['I']]==0; an=np.digitize(d['R'],ANN)-1; k=red&(an>=0)&(an<5)
                if how[0]=='a': k&=d['r3']<1000
                p=np.ones(len(red)); p[k]=np.clip(sh[d['c'][k],an[k]],0,1); rng=np.random.default_rng(77+si)
                if 'stripped' in how:
                    u=np.ones(len(red)); x=S.strip[d['J']]
                    for c in range(3*si,3*si+3):
                        for a in range(5):
                            q=np.where(k&(d['c']==c)&(an==a))[0]; o=q[np.argsort(-x[q]+1e-7*rng.normal(size=len(q)))]; u[o]=(np.arange(len(o))+.5)/max(len(o),1)
                    keep[sa]=u<=p
                else: keep[sa]=rng.random(len(p))<p
            th=sim_run(S,M,keep=keep); dy=th['y']-base['y']; w=np.linalg.inv(res['C']); wt=w.sum(0)/w.sum(); v=dy@wt
            tr=sim_run(S,M,keep=keep,colour=COL[lab],want=0); vr=(tr['y']-SR[lab]['y'])@wt
            print(f'     removed {how}: f_all moves to {np.exp(2*v[0]):.3f} +- {2*v[1:].std():.3f} (plain mean {np.exp(2*dy[0].mean()):.3f}); red hosts alone {np.exp(2*vr[0]):.3f}; by class',np.exp(2*dy[0])); 
            if how[0]=='a' and 's' not in how[-5:]: print('        company after / sky, red',(tr['N'][0]/sr['N'][0]))
            sys.stdout.flush()
    print('\n4. RED AND BLUE APART at equal star mass')
    def lin(D,m):
        i=min(int(np.searchsorted(ms,m,side='right'))-1,len(ms)-2); i=max(i,0); f=(m-ms[i])/(ms[i+1]-ms[i]); return dict(y=(1-f)*D[ms[i]]['y']+f*D[ms[i+1]]['y'],N=(1-f)*D[ms[i]]['N']+f*D[ms[i+1]]['N'],nh=D[0]['nh'],np=D[0]['np'],sh=D[ms[i]]['sh'])
    ys=np.c_[sb['y'],sr['y']]; best=[]
    for m in list(ms)+[mb,ok[0],ok[-1],'sfr']:
        a,b=(SB[m],SR[m]) if m=='sfr' else (lin(SB,m),lin(SR,m))
        rb=combine(sb['y'],b['y']*0+a['y']); rr=combine(sr['y'],b['y']); D=combine(sb['y']-sr['y'],a['y']-b['y'])
        print(f"   {m if m=='sfr' else round(float(m),2)}: f_blue {rb['f']:.3f}+-{rb['ef']:.3f}  f_red {rr['f']:.3f}+-{rr['ef']:.3f}  blue/red {D['f']:.3f}+-{D['ef']:.3f} (chi2 of the ratio against 1: {D['y']@np.linalg.inv(D['C'])@D['y']:.1f}/9)")
    show(f'blue, link {mb:.2f}',sb,lin(SB,mb)); show(f'red, link {mb:.2f}',sr,lin(SR,mb)); show('blue, own sfr',sb,SB['sfr'],False); show('red, own sfr',sr,SR['sfr'],False)
    pickle.dump(dict(sk=sk,sb=sb,sr=sr,base=base,SB=SB,SR=SR,mb=mb),open(f'main_{area:.0f}.pkl','wb')); print('time',time.time()-t)
