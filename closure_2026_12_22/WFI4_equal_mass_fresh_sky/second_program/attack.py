from run import *
import bl
D=loadsky(); c=cfg1(); w0={'fresh':1,'old':2}[sys.argv[1]]; S,HS,share=skyall(D,w0,c); cum=cumul(D,w0,c); B=loadbox(); lm=boxmass(B,cum,c); r3,mi=satstars(B,lm)
O=[box(B,lm,ax,c) for ax in range(3)]; A2=lambda a: np.array2string(np.asarray(a),precision=2,suppress_small=True,max_line_width=220).replace('\n','')
def sh(mask=None,w=None,edge=None):
    I=S['I']; k=np.ones(len(I),bool) if mask is None else mask; ww=np.ones(len(I)) if w is None else w; vb=np.minimum((np.abs(S['dv'])/DB).astype(int),NB-1); H=np.zeros((40,2,2,3,NF,NB)); np.add.at(H,(S['pat'][I][k],S['red'][I][k].astype(int),(S['rp'][k]>=150).astype(int),S['sh'][I][k],S['fine'][I][k],vb[k]),ww[k]); return H
def bh(maskf=None,wf=None,dvs=None):
    H=np.zeros((3,27,2,NF,NB))
    for ax in range(3):
        for s in range(3):
            o=O[ax][s]; I=o['I']; k=np.ones(len(I),bool) if maskf is None else maskf(o,s); ww=np.ones(len(I)) if wf is None else wf(o,s); dv=o['dv'] if dvs is None else dvs[ax][s]; k=k&(np.abs(dv)<W); vb=np.minimum((np.abs(dv)/DB).astype(int),NB-1)
            np.add.at(H[s],(o['cube'][I][k],(o['rp'][k]>=150).astype(int),o['fine'][I][k],vb[k]),ww[k])
    return H
def go(nm,Hs,Hb): 
    M=meanf(*pulls(Hs,Hb)); m=[meanf(*pulls(Hs,Hb),mask=np.arange(3)[None,:].repeat(3,0)==i)['f'] for i in range(3)]; print('%-62s f %.3f +- %.3f chi2 %.1f/%d  by mass %s  pairs %d'%(nm,M['f'],M['e'],M['chi'],M['dof'],A2(m),(Hs>0).sum() and Hs.sum())); sys.stdout.flush(); return M
HB=bh(); M=go('base',HS,HB); s3,b3,t=pulls(HS,HB)
# 1 the law's own pattern over the nine classes
f=M['cls']; e=M['ecls']; tt=HS.sum((0,1,2)).sum(-1).reshape(3,3,3)
for ft in ACK:
    P=[]
    for N in NLAW:
        dvs=[[lawdv(B,lm,O[ax][s],r3,mi,N,ft)[0] for s in range(3)] for ax in range(3)]; P.append(fitw(wmatch(three(np.moveaxis(bh(dvs=dvs).sum(2),0,1).sum(0)),tt))/b3[0])
    P=np.array(P); g=np.exp(np.linspace(0,np.log(14),200)); Pg=np.array([[np.interp(np.log(g),np.log(NLAW),P[:,i,j]) for j in range(3)] for i in range(3)]).transpose(2,0,1); chi=(((f-Pg)/e)**2).sum((1,2)); i=chi.argmin()
    print('law',ft,'best single N %.1f chi2 %.1f for 8 (halos times one number: %.1f; halos as they are: %.1f); law at N 2 by star mass %s; N needed by star mass %s'%(g[i],chi[i],M['chi'],(((f-1)/e)**2).sum(),A2([np.average(P[3][:,j],weights=M['w'][:,j]) for j in range(3)]),A2([np.interp(np.average(f[:,j],weights=M['w'][:,j]),[np.average(p[:,j],weights=M['w'][:,j]) for p in P],NLAW,right=99) for j in range(3)])))
    for N in (2.,7.): j=NLAW.index(N); print('   N',N,'class by class',A2(P[j]),'chi2 %.1f'%(((f-P[j])/e)**2).sum())
# 2 same distances from the host
edges=np.array([30,60,90,120,150,200,250,300.01]); qS=np.digitize(S['rp'],edges)-1; mcS=S['fine'][S['I']]//3; nS=np.zeros((3,3,7)); np.add.at(nS,(S['sh'][S['I']],np.clip(mcS,0,2),qS),1.)
nB=np.zeros((3,3,7))
for ax in range(3):
    for s in range(3): o=O[ax][s]; np.add.at(nB[s],(o['fine'][o['I']]//3,np.digitize(o['rp'],edges)-1),1.)
rw=np.where(nB>0,(nS/nS.sum(-1,keepdims=True))/np.where(nB>0,nB/nB.sum(-1,keepdims=True),1),0)
print('distance shares sky over box, by shell, all masses (30 60 90 120 150 200 250):',A2((nS.sum(1)/nS.sum((1,2))[:,None])/(nB.sum(1)/nB.sum((1,2))[:,None]+1e-9)))
go('box weighted to the sky\'s distances from the host',HS,bh(wf=lambda o,s: rw[s][o['fine'][o['I']]//3,np.digitize(o['rp'],edges)-1]))
# 3 crowded hosts
nc=np.bincount(S['I'],minlength=len(S['lm'])); cnt=lambda o: np.bincount(o['I'],minlength=len(o['g']))
go('every host counts once (1 over its companions)',sh(w=1/nc[S['I']]),bh(wf=lambda o,s: 1/cnt(o)[o['I']]))
go('hosts with at most 3 companions',sh(nc[S['I']]<=3),bh(lambda o,s: cnt(o)[o['I']]<=3)); go('hosts with 4 or more',sh(nc[S['I']]>3),bh(lambda o,s: cnt(o)[o['I']]>3))
hs=np.array([[ (S['lone']&(S['sh']==s)&(S['fine']//3==i)).sum() for i in range(3)] for s in range(3)]); hb=np.array([[sum((O[ax][s]['lone']&(O[ax][s]['fine']//3==i)).sum() for ax in range(3)) for i in range(3)] for s in range(3)])
for lo,hi in ((1,1),(2,3),(4,99)):
    a=np.array([[((nc>=lo)&(nc<=hi)&(S['sh']==s)&(S['fine']//3==i)).sum() for i in range(3)] for s in range(3)])/hs; b=np.array([[sum(((cnt(O[ax][s])>=lo)&(cnt(O[ax][s])<=hi)&(O[ax][s]['fine']//3==i)).sum() for ax in range(3)) for i in range(3)] for s in range(3)])/hb; print('  share of hosts with %d to %d companions, sky over box'%(lo,hi),A2(a/b))
# 4 edges and holes
idx=S['idx']; ra=np.radians(D['ra']); de=np.radians(D['dec']); X=np.c_[np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)]; T=cKDTree(X); h=idx[S['h']]; full=np.ones(len(h),bool); th=1.0/DA(S['z']); e1=np.c_[-np.sin(ra[h]),np.cos(ra[h]),0*ra[h]]; e2=np.cross(X[h],e1)
for q in np.arange(16)*np.pi/8:
    for fr in (1.,.5): p=X[h]*np.cos(th*fr)[:,None]+np.sin(th*fr)[:,None]*(e1*np.cos(q)+e2*np.sin(q)); full&=T.query(p)[0]<np.radians(.25)
print('hosts with a full circle of 1 Mpc: %.3f'%full[S['lone']].mean()); go('sky hosts away from edges and holes',sh(full[S['I']]),HB); go('sky hosts near an edge or hole',sh(~full[S['I']]),HB)
# 5 colour alone
go('red hosts against all halos',np.concatenate([HS[:,1:]*1,0*HS[:,1:]],1),HB); go('blue hosts against all halos',np.concatenate([HS[:,:1],0*HS[:,:1]],1),HB)
R0=np.array([[ [(S['lone']&(S['red']==r)&(S['sh']==s)&(S['fine']==k)).sum() for k in range(NF)] for s in range(3)] for r in (False,True)]); nb=np.array([sum(np.bincount(O[ax][s]['fine'][O[ax][s]['lone']],minlength=NF) for ax in range(3)) for s in range(3)]); cb=HB.sum((1,2,4))/nb
for r,nm in ((0,'blue'),(1,'red')): print('  companions per lone',nm,'host, sky over box at equal star mass, by star mass',A2([HS[:,r,:,:,3*i:3*i+3].sum()/(R0[r][:,3*i:3*i+3]*cb[:,3*i:3*i+3]).sum() for i in range(3)]))
# 6 fit choices
def refit(W2,nm):
    n=int(W2/DB); g0=bl._g.copy(); ed=np.arange(n+1)*DB; cc=erf(ed[None]/SG[:,None]/np.sqrt(2)); g=np.diff(cc,axis=1)/cc[:,-1:]; L0=bl.LP.copy(); P=np.zeros_like(L0); P[:,:,:n]=np.log((1-BG)[None,:,None]*g[:,None,:]+BG[None,:,None]/n+1e-300); bl.LP=P; a=HS.copy(); a[...,n:]=0; b=HB.copy(); b[...,n:]=0; go(nm,a,b); bl.LP=L0
refit(1000,'speeds inside 1000 km/s only'); refit(750,'speeds inside 750 km/s only')
def rms(H,a=600.,b0=900.):
    v=(np.arange(NB)+.5)*DB; H=H-H[...,v>b0].mean(-1,keepdims=True); k=v<a; return (H*v**2)[...,k].sum(-1)/H[...,k].sum(-1)
fw=bl.fitw; globals()['fitw']=rms; go('no bell: mean square inside 600 less the level beyond 900',HS,HB); globals()['fitw']=fw
# 7 floor and shape
s=three(HS.sum((0,1,2))).sum(-2); b=wmatch(three(HB.sum((1,2))),tt)
for nm,H in (('sky',s),('box',b)): print('  share of pairs beyond 900 km/s',nm,A2(H[...,36:].sum(-1)/H.sum(-1)))
z=lambda H,s2: np.array([[ (H[i,j]*np.exp(-.5*((np.arange(NB)+.5)*DB)**2/s2[i,j])).sum()/H[i,j].sum() for j in range(3)] for i in range(3)])
# 8 which halos
for s in range(3):
    o=O[0][s]; g=o['g']; cen=B['upid'][g]==-1; f3=o['fine']//3; print('  shell',s,'log halo mass (Msun), median of lone central hosts by star mass',A2([np.log10(np.median(B['m'][g][o['lone']&cen&(f3==i)])/HB) for i in range(3)]),'and median over their companions',A2([np.log10(np.median(B['m'][g][o['I']][(cen[o['I']])&(f3[o['I']]==i)])/HB) for i in range(3)]))
# 9 star mass of blue moved
for d in (-.1,-.05,.05,.1):
    D2=dict(D); D2['lm1']=np.where(D['red'],D['lm1'],D['lm1']+d); S2,H2,sh2=skyall(D2,w0,c); HL=np.stack([np.stack([sum(bhist(O[ax][s],s) for ax in range(3))[:,0]]*2,1) for s in range(3)]); r=colratio(H2,HL); m=meanf(*pulls(H2,HB)); print('  blue star masses moved by %+.2f dex: blue over red %.3f +- %.3f (joint %.3f); f all %.3f'%(d,r['r'],r['e'],r['joint'],m['f']),flush=True)
# 10 random errors on the sky's star masses: what a further 0.1 dex does to blue over red
rg=np.random.default_rng(3)
for sg in (.05,.1):
    q=[]
    for _ in range(3): D2=dict(D); D2['lm1']=np.where(D['red'],D['lm1'],D['lm1']+rg.normal(0,sg,len(D['lm1']))); S2,H2,sh2=skyall(D2,w0,c); q.append(colratio(H2,HL)['r'])
    print('  blue star masses blurred by a further %.2f dex: blue over red %.3f'%(sg,np.mean(q)),flush=True)
