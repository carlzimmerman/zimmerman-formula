import json,sys,numpy as np
from scipy.stats import chi2 as X2
d=json.load(open(sys.argv[1]))['rows']
r0=d['canonical'][0]; print('keys',list(r0.keys()))
def key(r,*n):
    for k in n:
        if k in r: return r[k]
    raise KeyError(n)
for foot,a0 in (('canonical',9.3603e-11),('alt',1.1312e-10)):
    R=d[foot]; ids=[r['id'] for r in R]; cl=np.array([key(r,'cls','class','klass') for r in R])
    D=np.array([r['D'] for r in R]); own=np.array([key(r,'own','err','s') for r in R])
    V=np.array([key(r,'V','v','vlaw') for r in R]); Mb=np.array([np.log10(r['M']) if r['M']>100 else r['M'] for r in R])
    y=np.array([r['gN']/a0 if r['gN']<1e-5 else r['gN'] for r in R]); f=np.array([key(r,'f','fhot','f_hot') for r in R]); tau=np.array([key(r,'tau') for r in R])
    rk=np.array([key(r,'r','r_kpc','rkpc') for r in R])
    if V.max()<20: V=10**V
    ly=np.log10(y)
    n=len(D); e=.5+.5*10**ly/np.sqrt(10**(2*ly)+4*10**ly)   # my own sensitivity dlng/dlngN
    hot=np.isin(cl,['group','cluster'])
    def cov(mode,o):
        C=np.diag(o**2+.07**2)
        if mode=='shared':
            for s,m in ((.12,~hot),(.06,hot)): 
                v=s*e*m; C+=np.outer(v,v)
        return C
    vars_={'speed':np.log10(V),'gbar':ly,'hot':f,'mass':Mb,'tau':np.log10(tau)}
    def fit(A,C,DD):
        L=np.linalg.cholesky(C); q=np.linalg.solve(L,DD); W=np.linalg.solve(L,A)
        b,*_=np.linalg.lstsq(W,q,rcond=None); return ((q-W@b)**2).sum()
    for mode,o,sel,lab in (('ind',own,np.ones(n,bool),'independent, all'),('shared',own,np.ones(n,bool),'my shared errors, all'),
                 ('shared',np.where(np.isclose(own,.05),.15,own),np.ones(n,bool),'0.05 guesses tripled'),
                 ('shared',own,cl!='hosted','no hosted'),('shared',np.where(np.isclose(own,.05),.15,own),cl!='hosted','no hosted, guesses tripled')):
        C=cov(mode,o)[np.ix_(sel,sel)]; DD=D[sel].copy(); m=len(DD); best=[]
        if 'MUT' in sys.argv: DD=0.2*f[sel]
        for k,x in vars_.items():
            x=x[sel]; c=fit(np.c_[np.ones(m),x],C,DD); best.append((X2.sf(c,m-2),k+' line',c,m-2))
            u=np.unique(x); cs=min((fit(np.c_[x<=t,x>t].astype(float),C,DD),t) for t in (u[:-1]+u[1:])/2)
            best.append((X2.sf(cs[0],m-3),k+' step@%.2f'%cs[1],cs[0],m-3))
        best.sort(reverse=True); print(foot,lab,'| best:',' ; '.join('%s chi2 %.0f/%d p %.1e'%(b[1],b[2],b[3],b[0]) for b in best[:3]))
    if foot=='canonical':
        G=6.674e-11; kpc=3.0857e19; gN=a0*10**ly; gl=.5*(gN+np.sqrt(gN**2+4*a0*gN)); go=gl*10**D
        Mx=(go-gl)*(rk*kpc)**2/G/1.989e30; rho=3*(go-gl)/(4*np.pi*G*rk*kpc); rc=8.5e-27
        print('\nPOST HOC: extra mass beyond the law'); 
        for i in np.argsort(rk):
            if cl[i]!='hosted': print('%-15s r %7.1f kpc D %+.3f  lgMb %.2f  Mx/Mb(enc) %+7.2f  rho_x/rho_crit %+9.0f'%(ids[i],rk[i],D[i],Mb[i],(go-gl)[i]/gN[i],rho[i]/rc))
