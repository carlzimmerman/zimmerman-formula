"""HBM4 second program: tables from spectra (real or planted) and the planted skies."""
import load as ld, lines as ln, model as md, numpy as np
C10=np.log(10.)
def tables(grid,g,spectra=None,k=None,err=.03,which='A',W50=None,progress=False):
    """K and W tables of one sample; spectra: list of (v,f), else the real ones"""
    k=ln.KP if k is None else k; J=len(g['cz']); K=np.zeros((J,grid.M,grid.N,grid.nI),'f4')
    for j in range(J):
        v,f=(g['spec'][j][:2] if spectra is None else spectra[j]); tot=np.hypot(g['rms'][j],err*1000*g['S'][j]/g['W50'][j])
        K[j]=grid.build(ln.lnlike(v,f,g['cz'][j],tot,grid.tm),g['xR'][j],k)
        if progress and j%25==0: print('table',which,j,flush=True)
    return g,K,grid.widths(g['xR'],k,which)
def draw_nuisance(rng):
    def tn(f,lo,hi):
        while True:
            x=f()
            if lo<x<hi: return x
    u=rng.uniform; h=lambda s:abs(rng.normal(0,s))
    return dict(s=tn(lambda:h(.2),.02,.8),f=u(0,1),sig0=tn(lambda:rng.normal(7.5,1.5),4,12),rt0=u(.02,1.4),ts=tn(lambda:h(1),.3,3),tr=tn(lambda:h(.2),.06,.6),q0=u(.15,.5),
        ggA=u(-1,3),ggC=u(-1,3),eA=u(.02,.2),eC=u(.02,.2),tA=u(3,7),dA=u(-.2,.8),wA=u(.03,.3))
def draws(rng,d,D,s,vl,xR,n,k,grid,found):
    """n draws of one galaxy's hidden numbers from the model; found(W): chance"""
    VR=vl*10**((D+d['s']*rng.normal(size=n))/2)
    def cut(mu,sd,lo,hi): a,b=md.ndtr((lo-mu)/sd),md.ndtr((hi-mu)/sd); return np.clip(mu+sd*md.ndtri(rng.uniform(a,b,n)),lo,hi)
    sig=cut(d['sig0'],d['ts'],4,12); rt=cut(d['rt0'],d['tr'],.02,1.46)
    ci=rng.uniform(size=4*n); q=np.sqrt(ci**2*(1-d['q0']**2)+d['q0']**2); gg=d['gg'+s]; w=q**gg; ci=ci[rng.random(4*n)<w/max(1,d['q0']**gg)]; ci=rng.choice(ci,n)
    cg=np.where(rng.random(n)<d['f'],ci,rng.uniform(size=n)); u=md.vrot(VR,sig,rt,xR,k)*np.sqrt(1-cg**2)
    W=grid.tm['W'+s]; a=(sig-grid.S[0])/(grid.S[1]-grid.S[0]); b=(rt-grid.R[0])/(grid.R[1]-grid.R[0]); ia=np.minimum(a.astype(int),grid.ns-2); ib=np.minimum(b.astype(int),grid.nr-2); a-=ia; b-=ib
    t=np.minimum(u,299.99)/grid.U[1]; iu=t.astype(int); t=t-iu; w=0
    for x,p in ((0,1-t),(1,t)):
        for y,q_ in ((0,1-a),(1,a)):
            for z,r in ((0,1-b),(1,b)): w=w+p*q_*r*W[iu+x,ia+y,ib+z]
    w=w*np.maximum(u/300,1); return dict(u=u,sig=sig,rt=rt,ci=ci,cg=cg,W=w,p=found(w),VR=VR)
def rice(rng,d,s,ci):
    qi=np.sqrt(ci**2*(1-d['q0']**2)+d['q0']**2); n=np.shape(ci)
    while True:
        y=np.hypot(1-qi+d['e'+s]*rng.normal(size=n),d['e'+s]*rng.normal(size=n))
        if np.ndim(y)>0 or y<.98: return 1-y
def chance(g,j,s,d):
    if s=='A': return lambda W: md.ndtr((1000*g['S'][j]/W)*np.sqrt(W/20)/(g['rms'][j]*np.sqrt(g['dv'][j]/10))-d['tA'])
    return lambda W: md.ndtr((np.log10(g['S'][j])-.5*np.log10(W)+1.207+d['dA'])/d['wA'])
def noise_piece(rng,data,s,j,need):
    """a stretch of real channels, all more than 300 km/s from the galaxy, unmasked, scaled to its rms"""
    order=[(s,j)]+[(a,b) for a,b in ((('A',i) if i<99 else ('C',i-99)) for i in rng.permutation(143))]
    for a,b in order:
        v,f,m,med=data[a]['spec'][b]; far=(np.abs(v-data[a]['cz'][b])>300)&np.isfinite(f); y=(f-med)/data[a]['rms'][b]
        c=np.concatenate([[0],np.cumsum(far&(np.abs(y)<6))]); st=np.where(c[need:]-c[:-need]==need)[0]
        st=[i for i in st[rng.permutation(len(st))[:20]] if ld.chan_index(v)[i+need-1]-ld.chan_index(v)[i]==need-1]
        if st: return y[st[0]:st[0]+need]*data[s]['rms'][j]
    raise RuntimeError
def plant(grid,data,D,seed,a0,k=None):
    """a sky: spectra, axis ratios and W50 of every real galaxy at truth D"""
    k=ln.KP if k is None else k; rng=np.random.default_rng(seed); d=draw_nuisance(rng); out={}
    for s in 'AC':
        g=dict(data[s]); vl=ld.vlaw(g,a0); q=[]; W=[]; sp=[]; H=[]; J=len(vl)
        for j in range(J):
            x=draws(rng,d,D,s,vl[j],g['xR'][j],20000,k,grid,chance(g,j,s,d)); i=rng.choice(20000,p=x['p']/x['p'].sum())
            while True:
                a=rng.normal(0,.25)
                if abs(a)<.5: break
            c=rng.uniform(-40,40); v0,f0=data[s]['spec'][j][:2]; m=np.abs(v0-g['cz'][j])<=300; v=v0[m]; dx=v-g['cz'][j]-c
            sg=np.hypot(x['sig'][i],ln.SP); xr=rng.choice(ln.PX,1); y=np.zeros(len(v)); ph=(np.arange(400)+.5)*np.pi/400
            los=x['u'][i]*(1-np.exp(-ln.PX/x['rt'][i]))[:,None]*np.cos(ph); wt=ln.PW[:,None]*(1+a*np.cos(ph))/400
            # exact sum over rings and angle, gathered in 0.5 km/s bins, then the gaussian
            h=np.bincount(np.rint(los/.5).astype(int).ravel()+3000,wt.ravel(),6001); b=(np.arange(6001)-3000)*.5; n=h>0
            y=1000*g['S'][j]*(np.exp(-.5*((dx[:,None]-b[n])/sg)**2)@h[n])/(sg*2.50662827)
            e=.03*1000*g['S'][j]/x['W'][i]*(np.linalg.cholesky(ln.cov(ld.chan_index(v)))@rng.normal(size=len(v)))
            sp.append((v,y+noise_piece(rng,data,s,j,len(v))+e)); W.append(x['W'][i]); q.append(float(rice(rng,d,s,x['ci'][i]))); H.append([x['u'][i],x['sig'][i],x['rt'][i],x['cg'][i]])
        g['q']=np.array(q); g['W50']=np.array(W); g['hidden']=np.array(H); out[s]=(g,sp)
    return out,d
