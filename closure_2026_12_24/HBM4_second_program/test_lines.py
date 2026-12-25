"""Known answers: table line likelihood against direct sums over centre, lopsidedness and numerical flux, on made-up spectra."""
import time,numpy as np,load as ld,lines as ln
tm=ln.templates('std'); rng=np.random.default_rng(1); v=np.arange(-300,300,5.33); C=ln.cov(np.arange(len(v))); Lc=np.linalg.cholesky(C)
for name,F in (('faint',500.),('bright',6000.)):
    T=tm['T0'][20,4,6]+.2*tm['T1'][20,4,6]; f=F*(ln.interp_matrix(np.clip(v-7,-298,297))@T)+2*Lc@rng.normal(size=len(v))+1
    t=time.time(); o,d=ln.lnlike(v,f,0.,2.,tm,True); el=time.time()-t; print(name,'seconds %.2f'%el,d,'finite',np.isfinite(o).all())
    m=ln.window(v,f,0.); x=v[m]; y=f[m]; Ci=np.linalg.inv(ln.cov(np.arange(m.sum()))*4); ref=[]; pts=[(20,4,6),(16,8,2),(22,1,9),(24,3,6)]
    B=np.stack([np.ones_like(x),x/250],1); CB=Ci@B; P=Ci-CB@np.linalg.solve(B.T@CB,CB.T)
    cs=np.arange(-40,40.01,.25); As=np.linspace(-.5,.5,81); wa=np.exp(-8*As**2); wa[[0,-1]]/=2; wa/=wa.sum(); Fg=np.linspace(0,3*F,1501); dF=Fg[1]
    for p in pts:
        L=[]
        for c in cs:
            S=ln.interp_matrix(x-c); X=S@tm['T0'][p]; Y=S@tm['T1'][p]; M=X[None]+As[:,None]*Y[None]; a=np.einsum('ij,jk,ik->i',M,P,M); b=M@P@y
            L.append(b[:,None]*Fg-.5*a[:,None]*Fg**2)
        L=np.array(L); mx=L.max(); w=np.ones(len(Fg)); w[0]=.5; ref.append(mx+np.log(np.einsum('caf,a,f->',np.exp(L-mx),wa,w)*dF*.25))
    got=[o[p] for p in pts]; print('   table ',np.round(np.array(got)-got[0],4)); print('   direct',np.round(np.array(ref)-ref[0],4))
    print('   lnL by u at sig 7.2, rt 0.8:',np.round(o[::15,4,6],1))
