import sys; from lib import *
smp=sys.argv[1]; rng=default_rng(5)
p=prep(np.load(B+f'stars_{smp}.npz')); n0=len(p['s']); p=cut(p,p['ok']); print(smp,'pairs',len(p['s']),'of',n0)
b=bank(1000000,'thermal',.6,rng); x=np.hypot(b['u'][:,0],b['u'][:,1]); print('orbit check: max u',x.max(),'median',np.median(x),' median 3D-iso check e',np.median(b['e']))
for f,a0 in A0.items():
    mod=model(p,a0,rng)
    print(f,'ye %.3f'%ye(a0),'model medians gamma1',np.round(mod[3],3),' N',[(binof(p,a0)==i).sum() for i in range(8)],flush=True)
    for G in (1.,1.1,1.2):
        o=[]
        I,R,W=mock(p,rng,ncopy=40,a0=a0,gammas=(G,)); n=len(p['s'])
        for t in range(40):
            q=slice(t*n,(t+1)*n); u=R[0][q]; w=(W[0][q]>0)*1.
            m,S,_=boot(p,a0,rng,60,u,w); g,k,c,_=fit(m,np.nanstd(S,0),mod); o.append((g,k,c))
        o=np.array(o); print(f'  put in {G:.2f}: got {o[:,0].mean():.3f} +- {o[:,0].std()/40**.5:.3f}, scatter {o[:,0].std():.3f}, k {o[:,1].mean():.3f}, chi2 {o[:,2].mean():.1f}',flush=True)
