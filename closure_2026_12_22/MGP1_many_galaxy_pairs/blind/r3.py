from replay import *
P=np.load('P.npy',allow_pickle=True).item();D=dirs(len(P['x']),12)
def W(x,v,k=slice(None),vc=1000.): return widths(x[k],v[k],P['mt'][k],P['w'][k],D[:,k],vc)
# checks: Kepler e=0.8, reversal
n0=np.load('run_none.npz')
X=dict(P);X['x']=n0['x'];X['v']=n0['v'];xb,vb,_=run(X,S=0,back=True);e=np.linalg.norm(xb-P['x'],axis=1);print('reversal err Mpc median/99%/max',np.percentile(e,[50,99,100]))
res={}
def go(n,A,B,k=slice(None)):
    a,c=W(*A,k);b,cb=W(*B,k);res[n]=a[:,0]/b[:,0];print('%-24s'%n,'p',np.round(res[n],3),'s0',np.round(b[:,0],1),'N ratio',np.round(c/cb,2),flush=True)
none=(n0['x'],n0['v'])
runs={}
for m in ('can0','can0.95','can3.5','alt0.76','m3_0','m3_0.95'):
    f=np.load('run_%s.npz'%m);runs[m]=(f['x'],f['v'],f['dm'])
sat=P['up'];dm=n0['dm'];print('share of pairs with closest approach (no push) <20,<50,<100 kpc',[(dm<q).mean().round(3) for q in (.02,.05,.1)])
for m in ('can0','can0.95'):
    go(m,runs[m][:2],none)
    k=~sat;go(m+' both centrals',runs[m][:2],none,k)
    for q in (.05,.1): go(m+' drop if merged<%g'%q,runs[m][:2],none,dm>q)
    # merged removed from each run by its own approach
    a,c=W(*runs[m][:2],runs[m][2]>.05);b,cb=W(*none,dm>.05);res[m+' own merge cut']=a[:,0]/b[:,0];print(m,'own-run cut 50 kpc p',np.round(a[:,0]/b[:,0],3),'N',np.round(c/cb,2),flush=True)
np.save('res3.npy',res,allow_pickle=True)
