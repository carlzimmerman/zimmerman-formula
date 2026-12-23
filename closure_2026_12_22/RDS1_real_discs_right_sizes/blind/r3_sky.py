"""Independent repeat of the sharper test: own bends, own error scheme (log-normal pull errors), own likelihood.
usage: r3_sky.py reading(S|P) mode(0: pull error 0.3 dex | m: pull also falls with own mass^-0.3 | g: errors shared in a group | c: a common scale error of 0.15 dex, unknown to the observer | d: the lane's slope and left-over) skies"""
import sys,time; rd,md,NS=sys.argv[1],sys.argv[2],int(sys.argv[3]); sys.argv=['x','n']; from b7_fit import *; t0=time.time(); rng=np.random.default_rng([5,ord(rd),ord(md)])
z=np.load(X+'r2_nodes.npz'); U,V,Y,dm,ds,kM,kS=(z[k] for k in('U','V','Y','dm','ds','kM','kS')); n=len(dm); K=100
def poly(u): return np.concatenate([np.ones((1,)+u.shape[1:]),u]+[(u[i]*u[j])[None] for i in range(4) for j in range(i,4)]+[u**3])
b0=Y[0]; YY=np.arcsinh(Y/(.05*np.abs(b0)+1e6)); co=np.linalg.lstsq(poly(U.T).T,YY[:35],rcond=None)[0]
def bend(u): return np.sinh(np.clip(np.einsum('pd,p...d->...d',co,poly(np.clip(u,-5,5))),-12,12))*(.05*np.abs(b0)+1e6)
D=d['dA'][:,:,0]; me=D.mean(1); keep=keepmask(0)&np.isfinite(YY).all(0)&(me!=0)
f0=(b0*me)**2*keep; Q=np.array([bend(v) for v in V]); print('emulator against exact at likely truths, weighted by forecast^2: median ratio %.3f, weighted rms %.3f'%(np.median((Q/Y[35:])[:,keep]),(((Q/Y[35:]-1)**2)@np.where(keep,f0,0)/f0.sum()).mean()**.5))
print('likely truth against table, S reading: bend ratio weighted by forecast^2 %.3f (exact)'%((Y[35:]*b0*me**2*keep).sum(1).mean()/f0.sum()))
lp=np.log10(np.abs(me)+1e-20); q=keep&(lp>np.median(lp)-1.5); mu=lp[q].mean(); kp=1-(.3/lp[q].std())**2; print('spread of lg pull %.2f, part kept %.2f'%(lp[q].std(),kp))
def truth(m):
    u=rng.normal(size=(4,m,n)); 
    if rd=='S': u[0]=-(1-kM)*dm/.2+kM**.5*u[0]; u[1]=-(1-kS)*ds/.1+kS**.5*u[1]
    a=D[np.arange(n),rng.integers(24,size=(m,n))]
    if md=='d': s=np.linalg.norm(np.load(os.path.join(HERE,'../../../_external_data/syn14_warps/fc_main.npz'))['dA'][:,:,0],axis=2).mean(1); a=.75*a+np.sign(me)*s*.27*rng.standard_t(4,size=(m,n))/2**.5
    else: a=a*10**(np.where(lp>mu-1.5,-(1-kp)*(lp-mu),0)+.3*kp**.5*rng.normal(size=(m,n)))
    if md=='g': # the pull errors of discs in one group are the same (same neighbours)
        gi=np.unique(np.load(os.path.join(HERE,'../../../_external_data/syn14_warps/sources.npz'))['gid'][np.load(os.path.join(HERE,'../../../_external_data/syn14_warps/sources.npz'))['own']],return_inverse=True)[1]; a=D[np.arange(n),rng.integers(24,size=(m,n))]*10**(np.where(lp>mu-1.5,-(1-kp)*(lp-mu),0)+.3*kp**.5*rng.normal(size=(m,gi.max()+1))[:,gi])
    if md=='c': a=a*10**(.15*rng.normal(size=(m,1)))   # one scale error common to all pulls, unknown to the observer
    if md=='m': a=a*10**(-.3*.2*u[0])
    return a*bend(u)/SC
_m=md; md='0' if md=='c' else md; G=truth(K).T[keep]; md=_m; w,e=d['w'][keep]/SC,d['e'][keep]/SC; w=w-np.median(w); BT=truth(NS)[:,keep]; bad=~np.isfinite(G).all(1); assert not bad.any(); m=np.abs(G.mean(1)); bn=np.digitize(m,np.percentile(m,[75,95,99])); G32=G.astype(np.float32)
print('discs',keep.sum(),'forecasts: median |mean| %.4f, 99 per cent %.3f, rms %.3f; mean forecast / table forecast, weighted %.2f'%(np.median(m),np.percentile(m,99),np.sqrt((m*m).mean()),(G.mean(1)*(b0*me*1/SC)[keep]).sum()/((b0*me/SC)[keep]**2).sum()),flush=True)
L2=np.log(2*np.pi)
def nll(p,y,A):
    fo=1/(1+np.exp(-p[1])); vo=np.exp(2*p[2])+e*e; c2=np.exp(2*p[3:])[bn]; v=c2+e*e; r=y-p[0]
    if A==0: m2=r*r; m1=r; c=-.5*r*r/v
    else:
        u=r[:,None].astype(np.float32)-np.float32(A)*G32; q=u*u*(-.5/v)[:,None].astype(np.float32); t=q.max(1); W=np.exp(q-t[:,None]); s=W.sum(1); c=t+np.log(s/K); W*=u; m1=W.sum(1)/s; W*=u; m2=W.sum(1)/s
    a=np.log(1-fo)+c-.5*np.log(v); b=np.log(fo)-.5*r*r/vo-.5*np.log(vo); l=np.logaddexp(a,b); po=np.exp(b-l); pc=1-po
    gr=np.r_[(pc*m1/v+po*r/vo).sum(),(po-fo).sum(),(po*(r*r/vo**2-1/vo)).sum()*np.exp(2*p[2]),np.bincount(bn,pc*(m2/v**2-1/v)*c2,4)]
    return -l.sum(),-gr
def T(y,As,st=[None]):
    o=[]; x=st[0] if st[0] is not None else np.array([0,-2.5,1.3,.2,.2,.2,.2])
    for A in(0,)+tuple(As):
        r=minimize(nll,x,args=(y,A),jac=True,method='L-BFGS-B',bounds=[(-1,1),(-6,-.8),(.6,3)]+[(-2,1.8)]*4); o.append(r.fun)
        if st[0] is None: st[0]=r.x
    return 2*(np.array(o[1:])-o[0])
As=(.55,1.); real=T(w,As); hw=lambda v:max(v.std(ddof=1),.5*np.diff(np.percentile(v,[16,84]))[0]); R={}
for A in(0,.45,.55,1.):
    R[A]=np.array([T(w*rng.choice([-1,1],len(w))+A*BT[i],As) for i in range(NS)]); v=R[A]
    for j,a in enumerate(As): print('skies with %.2f, T at %.2f: %.1f +- %.1f, top %.1f; real %.1f; z %.2f; skies at or above real %d of %d; below %.3f'%(A,a,v[:,j].mean(),hw(v[:,j]),v[:,j].max(),real[j],(real[j]-v[:,j].mean())/hw(v[:,j]),(v[:,j]>=real[j]).sum(),NS,(v[:,j]<real[j]).mean()),'skew %.2f'%(((v[:,j]-v[:,j].mean())**3).mean()/v[:,j].std()**3),'%.0fs'%(time.time()-t0),flush=True)
for A in(.45,.55): v=R[A][:,0]; print('power at',A,'%.1f'%((R[0][:,0].mean()-v.mean())/hw(v)))
np.savez(X+f'r3_{rd}{md}.npz',real=real,**{f'A{k}':v for k,v in R.items()})
