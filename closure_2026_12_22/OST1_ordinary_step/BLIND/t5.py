from lib import *
T=curves(table()); rng=np.random.default_rng(11); out={}
def prep(f,xmin=2.5,vm=80,need=True,V=None,names=None,**k):
    P=[]
    for g in select(T,vm,**k):
        i,o,u=windows(g['R'],4.5*g['Rd'])
        if need and (i.sum()<2 or o.sum()<2): continue
        if names and g['name'] not in names: continue
        s=(g['R']>=xmin*g['Rd'])&(g['V']>0)&(g['eV']>0)&(gN_of(g,0.)>0)
        if s.sum()<2: continue
        r,v,ev=g['R'][s],g['V'][s],g['eV'][s]/g['V'][s]
        fn=(lambda g,s,r:(lambda lu:.5*np.log(r*law(gN_of(g,lu,s),A0[f]))))(g,s,r)
        lr=np.log(r); P.append(dict(name=g['name'],y=np.log(v),lr=lr,D=abs(lr[:,None]-lr[None,:]),ev=ev,m=fn,sL=g['sL'],m0=fn(0.),d0=(fn(.05)-fn(-.05))/.1))
    return P
def nll(p,P,nl=False,sd=SD,mean=0.):
    sg,lam=math.exp(p[0]),math.exp(p[1]); t=0.
    for q in P:
        C0=sg**2*np.exp(-q['D']/lam)+np.diag(q['ev']**2)+q['sL']**2
        if nl:            # Laplace over the star mass
            Ci=np.linalg.inv(C0); lu=q.get('lu',0.)
            for _ in range(4):
                m=q['m'](lu); d=(q['m'](lu+.02)-q['m'](lu-.02))/.04; H=d@Ci@d+1/sd**2; lu=min(max(lu+(d@Ci@(q['y']-m)-lu/sd**2)/H,-3),3)
            q['lu']=lu; r=q['y']-q['m'](lu); _,ld=np.linalg.slogdet(C0); t+=.5*(r@Ci@r+(lu/sd)**2+ld+math.log(H*sd**2))
        else:
            C=C0+sd**2*np.outer(q['d0'],q['d0']); L=np.linalg.cholesky(C); z=np.linalg.solve(L,q['y']-q['m0']); t+=.5*z@z+np.log(np.diag(L)).sum()
    return t
def fitgp(P,nl=False,st=(-3.,-.7),err=True,**k):
    pen=lambda p:nll(p,P,nl,**k)+(1e3*max(0,abs(p[1])-4)**2)+(1e3*max(0,-9-p[0])**2)
    b=minimize(pen,st,method='Nelder-Mead',options=dict(xatol=1e-3,fatol=1e-3,maxiter=200)); x=b.x; r=dict(sigma=math.exp(x[0]),lam=math.exp(x[1]),nll=float(b.fun))
    if err:
        h=.08; H=np.zeros((2,2)); F=pen; E=np.eye(2)*h
        for i in range(2):
            for j in range(2): H[i,j]=(F(x+E[i]+E[j])-F(x+E[i]-E[j])-F(x-E[i]+E[j])+F(x-E[i]-E[j]))/(4*h*h)
        c=np.linalg.inv(H); r.update(els=float(math.sqrt(abs(c[0,0]))),ell=float(math.sqrt(abs(c[1,1]))),corr=float(c[0,1]/math.sqrt(abs(c[0,0]*c[1,1]))))
    return r
if __name__=='__main__':
    P=prep('canonical'); print('galaxies',len(P),'points',sum(len(q['y']) for q in P))
    # K4 on made-up misfits
    y0=[q['y'].copy() for q in P]; res=[]
    for _ in range(25):
        for q in P:
            n=len(q['ev']); C=.05**2*np.exp(-q['D']/.5)+np.diag(q['ev']**2)+1e-12*np.eye(n)
            q['y']=q['m'](rng.normal(0,SD))+rng.normal(0,q['sL'])+np.linalg.cholesky(C)@rng.normal(size=n)
        r=fitgp(P); res.append([math.log(r['sigma']/.05)/r['els'],math.log(r['lam']/.5)/r['ell'],r['sigma'],r['lam']])
    a=np.array(res); out['K4']=dict(pull_sigma=a[:,0].mean(),pull_lam=a[:,1].mean(),sd=[a[:,0].std(),a[:,1].std()],mean_sigma=a[:,2].mean(),med_lam=float(np.median(a[:,3]))); print('K4',out['K4'])
    for q,y in zip(P,y0): q['y']=y
    for f in FT:
        P=prep(f); r=fitgp(P); out[f]=dict(main=r); print(f,'main',r)
        r=fitgp(P,nl=True,err=False); out[f]['laplace']=r; print('  nonlinear star mass',r)
        for nm,PP in (('Q1',prep(f,qmax=1)),('V150',prep(f,vm=150)),('all_with_2pts',prep(f,need=False)),('beyond_3.24',prep(f,xmin=3.24)),('no_smallerr',[q for q in P if np.median(q['ev'])>.015])):
            r=fitgp(PP); r['ng']=len(PP); out[f][nm]=r; print('  ',nm,r)
        # each galaxy's push: leave one out on the likelihood is dear; per-galaxy best sigma at the common length instead
        per=[]
        for q in P:
            g=np.linspace(-6,-1,26); L=[nll((x,math.log(out[f]['main']['lam'])),[q]) for x in g]; per.append((float(math.exp(g[int(np.argmin(L))])),q['name']))
        per.sort(); out[f]['per']=per; print('  per galaxy sigma, middle',np.median([x[0] for x in per]),'top',per[-8:],'below .01:',sum(x[0]<.01 for x in per))
    json.dump(out,open('t5.json','w'),default=float)
