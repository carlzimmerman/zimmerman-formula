from run import *
D=loadsky(); c=cfg(); S,HS,share=skyall(D,1,c); cum=cumul(D,1,c); B=loadbox(); lm=boxmass(B,cum,c); r3,mi=satstars(B,lm); rg=np.random.default_rng(5)
hn=np.array([np.bincount(S['fine'][S['lone']&(S['sh']==s)],minlength=NF) for s in range(3)])
O=[box(B,lm,ax,c) for ax in range(3)]; LD={('canonical',1.15):[],('canonical',2.):[],('alt',7.):[]}
for k in LD: LD[k]=[[lawdv(B,lm,O[ax][s],r3,mi,k[1],k[0])[0] for s in range(3)] for ax in range(3)]
HB=np.stack([sum(bhist(O[ax][s],s)[:,0] for ax in range(3)) for s in range(3)])
lab=[[~labels(B,O[ax][s],share[s],'link0',rg) for s in range(3)] for ax in range(3)]
HL=np.stack([sum(bhist(O[ax][s],s,colour=lab[ax][s]) for ax in range(3)) for s in range(3)])
def mock(world=None,col=False):
    H=np.zeros((40,2,2,3,NF,NB))
    for s in range(3):
        for f in range(NF):
            cnt=rg.multinomial(hn[s,f],[1/3]*3)
            for ax in range(3):
                o=O[ax][s]; q=np.flatnonzero(o['lone']&(o['fine']==f)); mult=np.bincount(rg.choice(q,cnt[ax]),minlength=len(o['g'])) if len(q) else None
                if mult is None: continue
                pat=rg.integers(0,40,len(o['g'])); I=o['I']; m=mult[I]; k=m>0; dv=o['dv'] if world is None else LD[world][ax][s]; k&=np.abs(dv)<W; vb=np.minimum((np.abs(dv)/DB).astype(int),NB-1)
                np.add.at(H,(pat[I][k],lab[ax][s][I][k].astype(int),(o['rp'][k]>=150).astype(int),s,f,vb[k]),m[k].astype(float))
    return H
for w,n in ((None,60),(('canonical',1.15),25),(('canonical',2.),25),(('alt',7.),25)):
    F=[];E=[];X=[];J=[];EJ=[];ER=[];chi=[];io=[]
    for t in range(n):
        H=mock(w); M=meanf(*pulls(H,HB)); F.append(M['f']); E.append(M['e']); chi.append(M['chi']); a=[meanf(*pulls(H,HB,r))['f'] for r in (0,1)]; io.append(a)
        if w is None: r=colratio(H,HL); X.append(r['r']); ER.append(r['e']); J.append(r['joint']); EJ.append(r['ej'])
    print('planted',w,'f mean %.3f scatter %.3f mean error %.3f chi2 %.1f in %.3f out %.3f'%(np.mean(F),np.std(F),np.mean(E),np.mean(chi),*np.mean(io,0)))
    if w is None: print('  blue over red planted at 1: weighted mean %.3f scatter %.3f mean error %.3f; joint fit %.3f scatter %.3f mean error %.3f'%(np.mean(X),np.std(X),np.mean(ER),np.mean(J),np.std(J),np.mean(EJ)),flush=True)
