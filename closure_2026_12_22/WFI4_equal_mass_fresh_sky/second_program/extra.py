from run import *
import run, bl
D=loadsky(); c=cfg1(); w0={'fresh':1,'old':2}[sys.argv[1]]; S,HS,share=skyall(D,w0,c); cum=cumul(D,w0,c); B=loadbox(); lm=boxmass(B,cum,c); r3,mi=satstars(B,lm)
O=[box(B,lm,ax,c) for ax in range(3)]; A2=lambda a: np.array2string(np.asarray(a),precision=2,suppress_small=True,max_line_width=220).replace('\n','')
def bh(dvs=None): return np.stack([sum(bhist(O[ax][s],s,dv=None if dvs is None else dvs[ax][s])[:,0] for ax in range(3)) for s in range(3)])
def go(nm,Hs,Hb,k=None): M=meanf(*pulls(Hs,Hb)); m=[meanf(*pulls(Hs,Hb),mask=np.arange(3)[None,:].repeat(3,0)==i) for i in range(3)]; print('%-50s f %.3f +- %.3f chi2 %.1f/%d  by mass %s +- %s'%(nm,M['f'],M['e'],M['chi'],M['dof'],A2([x['f'] for x in m]),A2([x['e'] for x in m])),flush=True); return M
H0_=bh(); M=go('all',HS,H0_)
one=lambda r: np.concatenate([HS[:,r:r+1],0*HS[:,r:r+1]],1)
Mb=go('blue hosts',one(0),H0_); Mr=go('red hosts',one(1),H0_)
LH={}
for ft in ACK:
    for N in [.7]+NLAW: LH[ft,N]=bh([[lawdv(B,lm,O[ax][s],r3,mi,N,ft)[0] for s in range(3)] for ax in range(3)])
for nm,X,MM in (('blue',one(0),Mb),('red',one(1),Mr),('all',HS,M)):
    t=X.sum((0,1,2)).sum(-1).reshape(3,3,3); b0=fitw(wmatch(three(H0_.sum((1,2))),t))
    for ft in ACK:
        P=np.array([fitw(wmatch(three(LH[ft,N].sum((1,2))),t))/b0 for N in [.7]+NLAW]); v=np.array([np.nansum(MM['w']*p) for p in P]); g=np.exp(np.linspace(np.log(.7),np.log(14),300)); L=np.log([.7]+NLAW); e=MM['ecls']; Pg=np.array([[np.interp(np.log(g),L,P[:,i,j]) for j in range(3)] for i in range(3)]).transpose(2,0,1); chi=np.nansum(np.where(MM['w']>0,((MM['cls']-Pg)/e)**2,0),axis=(1,2)); inv=lambda f: np.exp(np.interp(f,v,L)); E=np.hypot(MM['e'],.06)
        print('  %-5s %-9s star masses the law needs %.1f (%.1f to %.1f); best single N %.1f with chi2 %.1f against %.1f for halos times one number, %d classes'%(nm,ft,inv(MM['f']),inv(MM['f']-E),inv(MM['f']+E),g[chi.argmin()],chi.min(),MM['chi'],MM['dof']+1))
for s in range(3):
    o=O[0][s]; g=o['g']; cen=B['upid'][g]==-1; f3=o['fine']//3; q=o['I']; print('  shell',s,'log halo mass (Msun): median of lone central hosts by star mass',A2([np.log10(np.median(B['m'][g][o['lone']&cen&(f3==i)])/bl.HB) for i in range(3)]),'median over their companions',A2([np.log10(np.median(B['m'][g][q][cen[q]&(f3[q]==i)])/bl.HB) for i in range(3)]))
def rms(H,a=600.,b0=900.):
    v=(np.arange(NB)+.5)*DB; H=H-H[...,v>b0].mean(-1,keepdims=True); k=v<a; return (H*v**2)[...,k].sum(-1)/H[...,k].sum(-1)
f0=run.fitw; run.fitw=rms; go('no bell: mean square inside 600 less level beyond 900',HS,H0_); run.fitw=f0
full=np.ones(len(S['h']),bool); ra=np.radians(D['ra']); de=np.radians(D['dec']); X=np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]; T=cKDTree(X); h=S['idx'][S['h']]; e1=np.c_[-np.sin(ra[h]),np.cos(ra[h]),0*ra[h]]; e2=np.cross(X[h],e1); th=np.radians(.5)
for q in np.arange(16)*np.pi/8: full&=T.query(X[h]*np.cos(th)+np.sin(th)*(e1*np.cos(q)+e2*np.sin(q)))[0]<np.radians(.25)
I=S['I']; k=full[I]; S2=dict(S); 
for kk in ('I','J','dv','rp','lmj','redj'): S2[kk]=S[kk][k]
print('hosts more than about 0.25 degree from an edge or hole %.3f'%full[S['lone']].mean()); go('sky hosts away from edges and holes',skyhist(S2),H0_)
# shapes: a colour split of the window
HL=np.stack([sum(bhist(O[ax][s],s,colour=~labels(B,O[ax][s],share[s],'sfr',np.random.default_rng(ax),0.)) for ax in range(3)) for s in range(3)])
def win(W2):
    n=int(W2/DB); ed=np.arange(n+1)*DB; cc=erf(ed[None]/SG[:,None]/np.sqrt(2)); g=np.diff(cc,axis=1)/cc[:,-1:]; P=np.zeros_like(bl.LP); P[:,:,:n]=np.log((1-BG)[None,:,None]*g[:,None,:]+BG[None,:,None]/n+1e-300); return P,n
L0=bl.LP
for W2 in (750,1000,1250,1500):
    bl.LP,n=win(W2); a=HS.copy(); a[...,n:]=0; b=H0_.copy(); b[...,n:]=0; l=HL.copy(); l[...,n:]=0; go('window %d'%W2,a,b); r=colratio(a,l); print('    blue over red (own star formation) %.3f +- %.3f joint %.3f'%(r['r'],r['e'],r['joint']),flush=True)
bl.LP=L0
