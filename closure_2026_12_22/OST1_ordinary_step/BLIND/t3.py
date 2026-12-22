from lib import *
import lib
T=curves(table()); out={}
# ---------- NFW steps, same points, same priors, two free numbers more
def nf(x): return (np.log1p(x)-x/(1+x))/x
def nfw_gal(g,X):
    i,o,u=windows(g['R'],X); u=u&(g['V']>0)&(g['eV']>0); i&=u;o&=u
    if i.sum()<2 or o.sum()<2: return None
    r,v,ev=g['R'][u],g['V'][u],g['eV'][u]; ev=ev/v
    def e(p):
        q=np.exp(p[0]); vb=g['V2g'][u]+q*(.5*g['V2d'][u]+.7*g['V2b'][u])
        return np.log(v)-.5*np.log(np.maximum(vb+np.exp(2*p[2])*nf(r/np.exp(p[3])),1.))
    F=lambda p:np.concatenate([(e(p)-p[1])/ev,[p[0]/SD,p[1]/g['sL']]])
    b=None
    for lr in (1.,2.5,4.):
        q=least_squares(F,[0.,0.,math.log(max(v)*1.8),lr],bounds=([-2.5,-2,0,-1.5],[2.5,2,8,6.5]),x_scale=[.2,.1,.3,.5])
        if b is None or q.cost<b.cost: b=q
    d=e(b.x); ii,oo=i[u],o[u]
    return dict(name=g['name'],S=float(d[oo].mean()-d[ii].mean()),e=math.sqrt((ev[oo]**2).sum()/oo.sum()**2+(ev[ii]**2).sum()/ii.sum()**2),chi=float(2*b.cost))
def nfw_mw():
    Li=np.linalg.inv(np.linalg.cholesky(MC))
    mv=lambda p:np.sqrt(p[0]*MS+MG+np.exp(2*p[1])*nf(MR/np.exp(p[2])))
    F=lambda p:np.concatenate([Li@(MV-mv(p)),[(p[0]-1)/.105]]); b=None
    for lr in (1.,2.5,4.):
        q=least_squares(F,[1.,6.,lr],bounds=([.3,0,-1.5],[2,8,6.5]))
        if b is None or q.cost<b.cost: b=q
    i,o,u=windows(MR,11.5); d=np.log(MV/mv(b.x)); return dict(S=float(d[o].mean()-d[i].mean()),e=mw_step('canonical')['e'],s=float(b.x[0]),chi=float(2*b.cost))
rows=[nfw_gal(g,4.5*g['Rd']) for g in select(T)]; rows=[r for r in rows if r]
m=nfw_mw(); v=verdict(rows,m); out['nfw']=v; out['nfw_mw']=m; print('NFW',{k:(round(x,4) if isinstance(x,float) else x) for k,x in v.items()},m)
print('  chi2 sum over sample NFW',sum(r['chi'] for r in rows))
for f in FT:
    O={}; head=sample(T,f); mw=mw_step(f,full=True); S=np.array([r['S'] for r in head]);e=np.array([r['e'] for r in head]); mu,sg,emu,L0=ml(S,e)
    print('=====',f,'chi2 sum law',sum(r['chi'] for r in head))
    # largest step at any X
    big={}
    for g in select(T):
        best=None
        for X in g['Rd']*np.exp(np.arange(math.log(2.5),math.log(max(g['R'][-1]/g['Rd'],2.51)),.04)):
            r=step_sparc(g,X,A0[f])
            if r and r['e']<=.03 and (best is None or abs(r['S'])>abs(best['S'])): best=dict(r,xd=X/g['Rd'])
        if best: big[g['name']]=best
    bm=None
    for X in np.exp(np.arange(math.log(6.375),math.log(16.),.01)):
        i,o,u=windows(MR,X)
        if i.sum()<2 or o.sum()<2: continue
        r=mw_step(f,X=X)
        if bm is None or abs(r['S'])>abs(bm['S']): bm=dict(r,X=float(X))
    a=np.array([abs(b['S']) for b in big.values()]); O['maxX']=dict(mw=bm,n=len(a),n_ge=int((a>=abs(bm['S'])).sum()),median=float(np.median(a)),n_ge_plus=int(sum(b['S']>=bm['S'] for b in big.values())),n_ge_head=int((a>=mw['S']).sum()),gal={k:(b['S'],b['e'],b['xd']) for k,b in big.items()})
    print('max any X: MW',bm['S'],'at',bm['X'],'galaxies(e<=.03)',len(a),'as large',O['maxX']['n_ge'],'of them upward',O['maxX']['n_ge_plus'],'median',np.median(a))
    # normality
    from scipy.stats import shapiro,kurtosis,spearmanr
    z=(S-mu)/np.sqrt(sg**2+e**2); O['norm']=dict(shapiro=float(shapiro(z)[1]),kurt=float(kurtosis(z)),zmax=float(abs(z).max())); print('pulls',O['norm'])
    # profile of sigma and predictive p
    gs=np.linspace(0,.09,361); LL=[];pp=[];mm=[]
    for q in gs:
        vv=q*q+e**2; m1=(S/vv).sum()/(1/vv).sum(); em=1/math.sqrt((1/vv).sum()); LL.append(-.5*(np.log(vv)+(S-m1)**2/vv).sum()); mm.append(math.log(em)); pp.append(2*norm.sf(abs(mw['S']-m1)/math.sqrt(q*q+mw['e']**2+em**2)))
    LL,pp=np.array(LL),np.array(pp); d=2*(LL.max()-LL); O['sigma68']=(float(gs[d<=1].min()),float(gs[d<=1].max())); O['sigma95']=(float(gs[d<=3.84].min()),float(gs[d<=3.84].max()))
    w=np.exp(LL-LL.max()+np.array(mm)); O['p_predictive']=float((w*pp).sum()/w.sum()); O['p_at95']=(float(pp[d<=3.84].min()),float(pp[d<=3.84].max())); O['p_at68']=(float(pp[d<=1].min()),float(pp[d<=1].max()))
    print('sigma 68',O['sigma68'],'95',O['sigma95'],'p predictive',O['p_predictive'],'p over 68/95',O['p_at68'],O['p_at95'],'sigma needed for p=.05',float(gs[np.argmax(pp>=.05)]))
    # Student t (scale mixture)
    from scipy.stats import gamma
    uq=(np.arange(400)+.5)/400
    def tfit(nu):
        W=1/gamma.ppf(uq,nu/2,scale=2/nu)
        def nll(p):
            vv=np.exp(2*p[1])*W[None,:]+e[:,None]**2; return -np.log((np.exp(-.5*(S-p[0])[:,None]**2/vv)/np.sqrt(vv)).mean(1)).sum()
        q=min((minimize(nll,[0.,ls],method='Nelder-Mead') for ls in (-4.8,-3.8)),key=lambda q:q.fun); sc=math.exp(q.x[1]); p=float((2*norm.sf(abs(mw['S']-q.x[0])/np.sqrt(sc**2*W+mw['e']**2+emu**2))).mean()); return dict(nll=float(q.fun),mu=float(q.x[0]),scale=sc,p=p)
    O['student']={str(nu):tfit(nu) for nu in (1,2,3,5,10,100)}; print('t:',{k:(round(x['nll'],2),round(x['scale'],4),round(x['p'],4)) for k,x in O['student'].items()},'normal nll',L0)
    # leave out / floors
    p0=[(verdict([r for r in head if r['name']!=n],mw)['p'],n,verdict([r for r in head if r['name']!=n],mw)['sigma']) for n in [r['name'] for r in head]]; p0.sort(); O['loo']=dict(low=p0[:3],high=p0[-3:]); print('leave one out p',p0[:3],p0[-3:])
    for fl in (.005,.01,.02,.03):
        r=[dict(q,e=math.hypot(q['e'],fl)) for q in head]; v=verdict(r,mw); O['floor%s'%fl]=(v['p'],v['sigma'])
    r=[q for q in head if q['e']<=.03]; v=verdict(r,mw); O['only_e003']=(v['p'],v['sigma'],v['mu'],v['e_mu'],v['n']); vs=np.array([q['S'] for q in r]); O['robust']=dict(mad=float(1.4826*np.median(abs(vs-np.median(vs)))),sd=float(vs.std()),n=len(vs))
    print('floors',{k:O[k] for k in O if k.startswith('floor')},'e<=.03',O['only_e003'],O['robust'])
    # p with raw rank for all
    O['rank_all']=int((abs(S-mu)>=abs(mw['S']-mu)).sum()); print('of all 44, as far:',O['rank_all'],'upward as high:',int((S>=mw['S']).sum()))
    # freedoms like for like
    keep=lib.SD
    lib.SD=.105; r=sample(T,f); v=verdict(r,mw); O['sparc_prior_10.5']={k:v[k] for k in ('word','p','p_raw','mu','e_mu','sigma')}; print('SPARC with our 10.5% prior',O['sparc_prior_10.5']); lib.SD=keep
    # MW with 0.11 dex and free level 5%
    def mwfree(sd,sL):
        C=MC/np.outer(MV,MV)+sL**2; Ci=np.linalg.inv(C); fn=lambda l:(lambda d:d@Ci@d+(l/sd)**2)(np.log(MV/mw_model(f,math.exp(l))))
        l=minimize_scalar(fn,bounds=(-2,2),method='bounded').x; i,o,u=windows(MR,11.5); d=np.log(MV/mw_model(f,math.exp(l))); return dict(S=float(d[o].mean()-d[i].mean()),e=mw['e'],s=math.exp(l))
    m2=mwfree(SD,.08); v=verdict(head,m2); O['mw_sparc_freedoms']={k:v[k] for k in ('word','p','p_raw','S_mw','s_mw')}; print('MW with SPARC freedoms',O['mw_sparc_freedoms'])
    # joint estimate of step, star mass, level (unbiased step with the full error)
    def joint(g,sd=SD):
        X=4.5*g['Rd']; i,o,u=windows(g['R'],X); u=u&(g['V']>0)&(g['eV']>0); i&=u;o&=u
        if i.sum()<2 or o.sum()<2: return None
        s=i|o; h=np.where(o[s],.5,-.5); r,v=g['R'][s],g['V'][s]; ev=g['eV'][s]/v
        F=lambda p:np.concatenate([(np.log(v)-.5*np.log(r*law(gN_of(g,p[0],s),A0[f]))-p[1]-p[2]*h)/ev,[p[0]/sd,p[1]/g['sL']]])
        q=least_squares(F,[0.,0.,0.],bounds=([-3,-3,-2],[3,3,2])); c=np.linalg.inv(q.jac.T@q.jac); return dict(name=g['name'],S=float(q.x[2]),e=float(math.sqrt(c[2,2])),lu=float(q.x[0]))
    jr=[joint(g) for g in select(T)]; jr=[r for r in jr if r]
    h=np.where(MR>11.5,.5,-.5); Li=np.linalg.inv(np.linalg.cholesky(MC/np.outer(MV,MV)))
    q=least_squares(lambda p:np.concatenate([Li@(np.log(MV/mw_model(f,p[0]))-p[1]*h),[(p[0]-1)/.105]]),[1.,0.]); c=np.linalg.inv(q.jac.T@q.jac); jm=dict(S=float(q.x[1]),e=float(math.sqrt(c[1,1])),s=float(q.x[0]))
    v=verdict(jr,jm); O['joint']={k:v[k] for k in ('word','p','p_raw','S_mw','e_mw','mu','e_mu','sigma','s_mw','k','nraw')}; print('JOINT step+mass+level',O['joint']); jj=[r['S'] for r in jr]; print('   joint rank',sum(abs(np.array(jj)-v['mu'])>=abs(jm['S']-v['mu'])),'chi2 MW',2*q.cost,'dof 16')
    O['joint_rows']=jr
    # correlations
    G_=[T[r['name']] for r in head]; ok=e<=.04; O['corr']={}
    for nm,x in (('Vflat',[g['Vf'] for g in G_]),('SBd',[g['SBd'] for g in G_]),('T',[g['T'] for g in G_]),('Rd',[g['Rd'] for g in G_]),('inc',[g['inc'] for g in G_]),('gasfrac',[1.33*g['MHI']/(1.33*g['MHI']+.5*g['L']) for g in G_]),('gN_X',[float(np.interp(4.5*g['Rd'],g['R'],gN_of(g,0.))) for g in G_]),('dist',[g['D'] for g in G_]),('lu',[r['lu'] for r in head])):
        x=np.array(x); q=spearmanr(x[ok],S[ok]); med=np.median(x); lo=ml(S[x<med],e[x<med]);hi=ml(S[x>=med],e[x>=med]); O['corr'][nm]=dict(rho=float(q[0]),p=float(q[1]),mu_low=(lo[0],lo[2],lo[1]),mu_high=(hi[0],hi[2],hi[1])); print('corr %-8s rho %+.2f p %.3f  low half mu %+.4f+-%.4f sig %.3f high %+.4f+-%.4f sig %.3f'%(nm,q[0],q[1],lo[0],lo[2],lo[1],hi[0],hi[2],hi[1]))
    out[f]=O
json.dump(out,open('t3.json','w'),default=float)
