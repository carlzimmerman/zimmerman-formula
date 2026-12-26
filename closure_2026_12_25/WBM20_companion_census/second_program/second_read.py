"""WBM20, second program, part 4: the one reading. Needs the made-up skies (second_sky_*) to have come back within 0.12.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, glob, numpy as np
import second_fit as F
from scipy.stats import chi2
LINE='Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.'
P=F.pairs(); N=len(P['s']); FT=('can','alt'); NAME={'can':'canonical','alt':'alt'}
SKY={}
for f in FT:
    for tr in (0,1):
        t=np.array([np.load(x)['t'][0] for x in sorted(glob.glob(os.path.join(F.DAT,'second_sky_%s_%d_main_*.npz'%(f,tr))))]); e=np.array([np.load(x)['er'][0] for x in sorted(glob.glob(os.path.join(F.DAT,'second_sky_%s_%d_main_*.npz'%(f,tr))))])
        SKY[f,tr]=(len(t),t.mean()-tr,t.std(ddof=1),e.mean())
print(LINE); print('G1 made-up skies'); 
for k,z in SKY.items(): print('  %-9s truth %d: %d skies, miss %+.3f, scatter of one %.3f, stated %.3f'%(NAME[k[0]],k[1],*z))
G1=all(z[0]==24 and abs(z[1])<=.12 for z in SKY.values()); print('  G1',G1)
if not G1: raise SystemExit('G1 fails: the real motions are not opened')
if os.environ.get('MADEUP'):                                              # rehearsal on one made-up sky, truth 0 or 1
    Q=F.loadb('can','main'); tr=int(os.environ['MADEUP']); z,_=F.sky(np.random.default_rng(99+tr),P,Q,F.lib(Q['row']),F.Hidden(Q['row']),'can',tr); ut,ur=z.T; print('REHEARSAL on a made-up sky, truth',tr)
else: v=F.motions(); ut=np.sum(v*P['tv'],1)/P['vc']; ur=np.sum(v*P['u'],1)/P['vc']
sp=np.hypot(ut,ur)
print('pairs %d; over the catalogue limit %d; under 1.7 times circular %d; 1.9 to 2.6: %d'%(N,(sp>P['vm']+2*P['sig']).sum(),(sp<1.7).sum(),((sp>1.9)&(sp<2.6)).sum()))
B={f:{r:None for r in F.ROWS} for f in FT}
R={f:{} for f in FT}; QM={f:F.loadb(f,'main') for f in FT}
for f in FT:
    for r in F.ROWS: R[f][r]=F.fit(QM[f] if r=='main' else F.loadb(f,r),P,ut,ur)
g=P['grade']; md=np.median(P['M'])
for f in FT:
    x=P['x'][f]
    S={'no sign of a companion on either star':g==0,'no strong or confirmed sign':g<=1,'near (under 250 pc)':P['d']<250,'far':P['d']>=250,'error under 0.05 of circular speed':P['sig']<.05,'RUWE under 1.1':P['ruwe']<1.1,'heavy half':P['M']>=md,'light half':P['M']<md,
       'without 1 to 6 a0':(x<1)|(x>6),'under 15 thousand au':P['s']<15,'close pairs over 1 thousand au only':P['s']>1,'old set alone':P['set']==0,'solved set alone':P['set']==1,'new set alone':P['set']==2,'without the old set':P['set']>0}
    for k,u in S.items(): R[f][k]=F.fit(QM[f],P,ut,ur,use=u)
    R[f]['no slope with mass']=F.fit(QM[f],P,ut,ur,slope=False); R[f]['c = 0 +- 0.25']=F.fit(QM[f],P,ut,ur,cprior=.25); R[f]['fs from the sum alone']=F.fit(QM[f],P,ut,ur,counts=False)
b=lambda f,r: R[f][r]['t'][0]
TOT={}; 
for f in FT:
    sc=np.sqrt((SKY[f,0][2]**2+SKY[f,1][2]**2)/2); hd=lambda p,q: abs(b(f,p)-b(f,q))/2; fam=[b(f,r) for r in ('main','published','round','long')]
    sy={'scatter on made-up skies':sc,'KEEP 0.10 / 0.40':hd('keep10','keep40'),'shorter / longer hidden orbits':hd('shorter','longer'),'mass ratios':hd('q_over_0.3','q_under_0.4'),'stability limits':hd('stab35','stab10'),'counts':hd('steeper','flatter'),'errors squared':hd('err168','err100'),'cut 1.5 / 2.0':hd('cut15','cut20'),'orbit shapes':(max(fam)-min(fam))/2,'miss on known answers':max(abs(SKY[f,0][1]),abs(SKY[f,1][1])),'form of the law, masses':.05}
    TOT[f]=(sc,np.sqrt(sum(z*z for z in sy.values()))); m=R[f]['main']; t,e=m['t'],m['er']
    print('\n==== %s'%NAME[f]); print('beta = %.3f, stated by the fit +- %.3f, total error %.3f: %.1f errors from Newton (0), %.1f from the law (1)'%(t[0],e[0],TOT[f][1],abs(t[0])/TOT[f][1],abs(1-t[0])/TOT[f][1]))
    print('  error pieces: '+'; '.join('%s %.3f'%(k,z) for k,z in sy.items()))
    for n,i in (('A',range(1,5)),('m',[5]),('fs',range(6,10)),('e (mix of orbits)',range(10,14)),('c',[14])): print('  %-18s'%n,'  '.join('%.3f +- %.3f'%(t[i],e[i]) for i in i))
    print('  fast pairs, by group (old near, old far, solved, new) and separation (under 1, 1 to 3, 3 to 8, over 8 thousand au): seen / bound with errors / hidden')
    for q in range(4): print('   ',['%d / %.1f / %.1f'%(m['No'][q*4+j],m['Nb'][q*4+j],m['Nh'][q*4+j]) for j in range(4)])
def err(f,r): 
    s,T=TOT[f]; e0=R[f]['main']['er'][0]; e=R[f][r]['er'][0]; return np.sqrt(T**2+max(0,(e/e0)**2-1)*s**2)
def word(bb,ee):
    D0=[abs(x)/y for x,y in zip(bb,ee)]; D1=[abs(1-x)/y for x,y in zip(bb,ee)]
    for nm,a,c in (('NEWTON',D0,D1),('THE BOOST',D1,D0)):
        if max(a)<=2 and min(c)>=3: return 'FAVOURS '+nm
        if max(a)<=2 and min(c)>=2: return 'LEANS '+('NEWTON' if nm=='NEWTON' else 'THE BOOST')
    return 'CANNOT TELL'
print('\nG2: means by seven bins of pull and by group'); G2=True; ED=[0,.3,1,3,10,30,100,1e9]
for f in FT:
    m=R[f]['main']; x=P['x'][f]; w=m['w']*m['inn']; j=np.searchsorted(ED,x)-1; q=j*4+P['group']; W=np.bincount(q,w,28); D=np.bincount(q,w*(m['y']-m['my']),28)/np.maximum(W,1e-9); z=D*np.sqrt(W); n=np.bincount(q,m['inn'],28); ok=n>=20; c=np.sum(z[ok]**2); p=chi2.sf(c,ok.sum()-6)
    Wj=np.bincount(j,w,7); Dj=np.bincount(j,w*(m['y']-m['my']),7)/Wj; My=np.bincount(j,w*m['y'],7)/Wj; Mm=np.bincount(j,w*m['my'],7)/Wj; cj=np.sum(Dj**2*Wj); red=np.sum(w*(m['y']-m['my'])**2)/m['inn'].sum()
    print('  %s: 28 cells chi2 %.1f for %d less 6: chance %.4f; seven bins chi2 %.1f, chance %.4f; spread of single pairs over the expected %.3f'%(NAME[f],c,ok.sum(),p,cj,chi2.sf(cj,4),np.sqrt(red))); G2&=p>.003 and chi2.sf(cj,4)>.003
    print('    pull/a0 under 0.3, 1, 3, 10, 30, 100, over:  n',np.bincount(j,m['inn'],7).astype(int)); print('    mean y ',My.round(3)); print('    model  ',Mm.round(3)); print('    error  ',(1/np.sqrt(Wj)).round(3)); print('    pulls of the 28 cells (rows = groups)'); print('   ',str(z.reshape(7,4).T.round(1)).replace('\n','\n    '))
print('  G2',G2,'\nG3: pairs over 6 a0, small against large errors'); G3=True
for f in FT:
    m=R[f]['main']; k=m['inn']&(P['x'][f]>6); med=np.median(P['sig'][k]); r=m['y']-m['my']; o=[]
    for u in (k&(P['sig']<med),k&(P['sig']>=med)): W=m['w'][u]; o+=[np.sum(W*r[u])/W.sum(),1/np.sqrt(W.sum())]
    z=(o[0]-o[2])/np.hypot(o[1],o[3]); G3&=abs(z)<=2.5; print('  %s: %.3f +- %.3f against %.3f +- %.3f: %.1f errors'%(NAME[f],*o,z))
print('  G3',G3,'\nG4: near and far'); G4=True; G5=True
def st(f,r): return R[f][r]['er'][0]*TOT[f][0]/R[f]['main']['er'][0]
for f in FT: a,c='near (under 250 pc)','far'; z=(b(f,a)-b(f,c))/np.hypot(st(f,a),st(f,c)); G4&=abs(z)<=2.5; print('  %s: %.3f +- %.3f, %.3f +- %.3f: %.1f errors'%(NAME[f],b(f,a),st(f,a),b(f,c),st(f,c),z))
print('  G4',G4,'\nG5: the three sets')
for f in FT:
    ks=('old set alone','solved set alone','new set alone'); bb=np.array([b(f,k) for k in ks]); ee=np.array([st(f,k) for k in ks]); mu=np.sum(bb/ee**2)/np.sum(1/ee**2); c=np.sum(((bb-mu)/ee)**2); p=chi2.sf(c,2); G5&=p>.003; print('  %s: '%NAME[f]+', '.join('%.3f +- %.3f'%z for z in zip(bb,ee))+': chance %.3f'%p)
print('  G5',G5)
raw=word([b(f,'main') for f in FT],[TOT[f][1] for f in FT]); allok=G1 and G2 and G3 and G4 and G5
print('\nTHE WORD: %s%s'%(raw if allok else 'CANNOT TELL','' if allok else ' (a check fails; without the checks the letter gives %s)'%raw))
print('\nrows: pairs under the cut (canonical); beta +- error, canonical and alt; word'); oth=[]
for r in R['can']:
    bb=[b(f,r) for f in FT]; ee=[err(f,r) for f in FT]; w=word(bb,ee); nv=r=='err271'
    if w!=raw and not nv: oth.append('%s (%.2f / %.2f: %s)'%(r,*bb,w))
    print('  %-40s %6d  %6.3f +- %.3f  %6.3f +- %.3f  %s%s'%(r,R['can'][r]['n'],bb[0],ee[0],bb[1],ee[1],w,' (no vote)' if nv else ''),' fs',R['can'][r]['t'][6:10].round(2))
print('\nrows with another word:','; '.join(oth) if oth else 'none'); print(LINE)
if not os.environ.get('MADEUP'): np.savez(os.path.join(F.DAT,'second_read.npz'),beta=[b(f,'main') for f in FT],tot=[TOT[f][1] for f in FT])
