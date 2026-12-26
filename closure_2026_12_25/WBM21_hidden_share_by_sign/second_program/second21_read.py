"""WBM21 with addendum A1, second program: the one reading. Main fit: pairs 4 arcsec or more apart, RUWE under 1.10. MADEUP=0 or 1: rehearsal on a made-up sky.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, glob, sys, numpy as np
import second21_fit as S
from second21_fit import F, DAT, FT, NAME
from scipy.stats import chi2
np.set_printoptions(linewidth=170,suppress=True); LINE=__doc__.strip().split('\n')[-1]; print(LINE)
P=S.pairs(); SKY={}; print('G1 made-up skies (signs carry hidden stars as in the strong pairs)')
for f in FT:
    for tr in (0,1):
        z=[np.load(q) for q in sorted(glob.glob(os.path.join(DAT,'second21_sky_%s_%d_main_*.npz'%(f,tr))))]; t=np.array([q['t'][0] for q in z]); c=np.array([q['chk'] for q in z]); SKY[f,tr]=(len(t),t.mean()-tr,t.std(ddof=1)); 
        print('  %-9s truth %d: %d skies, miss %+.3f, scatter of one %.3f, stated %.3f; of these G2 fails (28 cells / seven bins) %d / %d, G3 %d, G6 %d; spread of single pairs over expected %.3f'%(NAME[f],tr,len(t),t.mean()-tr,t.std(ddof=1),np.mean([q['er'][0] for q in z]),(c[:,0]<=.003).sum(),(c[:,1]<=.003).sum(),(abs(c[:,2])>2.5).sum(),(c[:,3]>3).sum(),c[:,4].mean()))
G1=all(z[0]==24 and abs(z[1])<=.12 for z in SKY.values()); print('  G1',G1)
if not G1: raise SystemExit('G1 fails: the real motions are not opened')
MU=os.environ.get('MADEUP')
if MU:
    tr=int(MU); Q=F.loadb('can','main'); T=np.load(os.path.join(DAT,'second21_strong.npz'))['can_%d_nocut'%tr]; Sq=dict(Q); Sq['h']=S.share(Q,P,T); u,_=F.sky(np.random.default_rng(990+tr),P,Sq,F.lib(Q['row']),F.Hidden(Q['row']),'can',tr); ut,ur=u.T; print('REHEARSAL on a made-up sky, truth',tr)
else: ut,ur=S.real(P)
R={f:{} for f in FT}; X={}; main=P['main']; md=np.median(P['M'][main]); g=P['grade']; al=main|True
def go(f,name,Q,k,**kw): R[f][name]=S.fit(S.subQ(Q,k),S.sub(P,k),ut[k],ur[k],**kw); R[f][name]['k']=k
NOV={'errors squared x 2.71','one factor a set, these cuts','signs only'}
LAB={'keep10':'KEEP 0.10','keep40':'KEEP 0.40','keepmine':'KEEP 0.27, mine','shorter':'shorter hidden orbits','longer':'longer hidden orbits','q_over_0.3':'mass ratios over 0.3','q_under_0.4':'mass ratios under 0.4','stab35':'stability limit 0.35','stab10':'stability limit 0.10','steeper':'steeper counts','flatter':'flatter counts','published':'orbit shapes published','round':'orbits round','long':'orbits long','err100':'errors squared x 1.00','err168':'errors squared x 1.68','err271':'errors squared x 2.71','cut15':'cut at 1.5','cut20':'cut at 2.0'}
for f in FT:
    x=P['x'][f]; Qm=F.loadb(f,'main'); go(f,'main',Qm,main)
    for r,l in LAB.items(): go(f,l,F.loadb(f,r),main)
    go(f,'signs + distance',Qm,main,form='sd'); go(f,'signs + distance, with d2',Qm,main,form='sd2'); go(f,'signs only',Qm,main,form='signs'); go(f,'one factor a set, these cuts',Qm,main,form='one')
    go(f,'no cut at all (WBM21, first pass)',Qm,al)
    for l,k in {'RUWE under 1.05':P['ruwe']<1.05,'RUWE under 1.02':P['ruwe']<1.02,'RUWE 1.02 and over':P['ruwe']>=1.02,'no sign of a companion on either star':g==0,'no strong or confirmed sign':g<=1,'near (under 250 pc)':P['d']<250,'far':P['d']>=250,'error under 0.05 of circular speed':P['sig']<.05,'heavy half':P['M']>=md,'light half':P['M']<md,'without 1 to 6 a0':(x<1)|(x>6),'under 15 thousand au':P['s']<15,'close pairs over 1 thousand au only':P['s']>1,'old set alone':P['set']==0,'solved set alone':P['set']==1,'new set alone':P['set']==2,'without the old set':P['set']>0}.items(): go(f,l,Qm,main&k)
    go(f,'no slope with mass',Qm,main,slope=False); go(f,'share with separation, c = 0 +- 0.08',Qm,main,csig=.08); go(f,'share with separation, c = 0 +- 0.25',Qm,main,csig=.25); go(f,'odds from the sum alone',Qm,main,counts=False)
    q=F.fit(Qm,P,ut,ur,use=main); X[f]=q
b=lambda f,r: R[f][r]['t'][0]; TOT={}
for f in FT:
    sc=np.sqrt((SKY[f,0][2]**2+SKY[f,1][2]**2)/2); hd=lambda p,q: abs(b(f,p)-b(f,q))/2; fam=[b(f,r) for r in ('main','orbit shapes published','orbits round','orbits long')]; fo=[b(f,r) for r in ('main','signs + distance','signs + distance, with d2')]
    sy={'scatter on made-up skies':sc,'KEEP 0.10 / 0.40':hd('KEEP 0.10','KEEP 0.40'),'shorter / longer hidden orbits':hd('shorter hidden orbits','longer hidden orbits'),'mass ratios':hd('mass ratios over 0.3','mass ratios under 0.4'),'stability limits':hd('stability limit 0.35','stability limit 0.10'),'counts':hd('steeper counts','flatter counts'),'errors squared':hd('errors squared x 1.68','errors squared x 1.00'),'cut 1.5 / 2.0':hd('cut at 1.5','cut at 2.0'),'orbit shapes':(max(fam)-min(fam))/2,'forms of the signs':(max(fo)-min(fo))/2,'miss on known answers':max(abs(SKY[f,0][1]),abs(SKY[f,1][1])),'floor':.05}
    TOT[f]=(sc,np.sqrt(sum(z*z for z in sy.values()))); m=R[f]['main']; t,e=m['t'],m['er']; k=m['k']; sg=P['sign'][k]; wk=P['x'][f][k]<1
    print('\n==== %s: %d pairs used, %d under the cut, %d under a0'%(NAME[f],k.sum(),m['n'],(wk&m['inn']).sum())); print('beta = %.3f, stated by the fit +- %.3f, total error %.3f: %.1f errors from Newton (0), %.1f from the law (1)'%(t[0],e[0],TOT[f][1],abs(t[0])/TOT[f][1],abs(1-t[0])/TOT[f][1])); print('  error pieces: '+'; '.join('%s %.3f'%q for q in sy.items()))
    for n,i in (('A',range(1,5)),('m',[5]),('e (mix of orbits)',range(18,22))): print('  %-18s'%n,'  '.join('%.3f +- %.3f'%(t[q],e[q]) for q in i))
    print('  odds: '+S.odds(t,e,m['fr'])); print('  share with a hidden star by sign (to 1.02, 1.05, 1.10): all %s, under a0 %s; census %s'%(np.array([m['f'][sg==q].mean() for q in range(3)]).round(3),np.array([m['f'][(sg==q)&wk].mean() for q in range(3)]).round(3),np.array([F.loadb(f,'main')['h'][k][sg==q].mean() for q in range(3)]).round(3)))
    print('  over the census, by set (old near, old far, solved, new): %s'%np.array([m['f'][P['group'][k]==q].mean()/F.loadb(f,'main')['h'][k][P['group'][k]==q].mean() for q in range(4)]).round(2)); print('  fast pairs seen / foretold: by sign %s / %s; by set %s / %s; by distance %s / %s'%(m['No'].reshape(4,4,3).sum((0,2))[:3],m['Mu'].reshape(4,4,3).sum((0,2))[:3].round(1),m['No'].reshape(4,12).sum(1),m['Mu'].reshape(4,12).sum(1).round(1),m['No'].reshape(16,3).sum(0),m['Mu'].reshape(16,3).sum(0).round(1)))
    print('  WBM20\'s fit with these cuts (one factor a set, c, old weights): beta %.3f +- %.3f, fs %s, c %.2f'%(X[f]['t'][0],X[f]['er'][0],X[f]['t'][6:10].round(2),X[f]['t'][14]))
def st(f,r): return R[f][r]['er'][0]*TOT[f][0]/R[f]['main']['er'][0]
def err(f,r): s,T=TOT[f]; q=R[f][r]['er'][0]/R[f]['main']['er'][0]; return np.sqrt(T**2+max(0,q*q-1)*s**2)
def word(bb,ee):
    D0=[abs(x)/y for x,y in zip(bb,ee)]; D1=[abs(1-x)/y for x,y in zip(bb,ee)]
    for nm,a,c in (('NEWTON',D0,D1),('THE BOOST',D1,D0)):
        if max(a)<=2 and min(c)>=3: return 'FAVOURS '+nm
        if max(a)<=2 and min(c)>=2: return 'LEANS '+nm
    return 'CANNOT TELL'
ED=[0,.3,1,3,10,30,100,1e9]
def checks(title,widen):
    ok=dict(G2=True,G3=True,G4=True,G5=True,G6=True); print('\n'+title)
    for f in FT:
        m=R[f]['main']; Pk=S.sub(P,m['k']); x=Pk['x'][f]; s=S.spread(m) if widen else 1.; B=S.bins(m,Pk,x,ED); p,pj=chi2.sf(B['c']/s**2,B['df']),chi2.sf(B['cj']/s**2,4); o,z=S.g3(m,Pk,x); z/=s; g6={q:np.array(v)/s for q,v in S.g6(m,Pk,x).items()}
        a,c='near (under 250 pc)','far'; z4=(b(f,a)-b(f,c))/np.hypot(st(f,a),st(f,c)); ks=('old set alone','solved set alone','new set alone'); bb=np.array([b(f,q) for q in ks]); ee=np.array([st(f,q) for q in ks]); mu=np.sum(bb/ee**2)/np.sum(1/ee**2); p5=chi2.sf(np.sum(((bb-mu)/ee)**2),2); m6=max(np.abs(v).max() for v in g6.values())
        ok['G2']&=p>.003 and pj>.003; ok['G3']&=abs(z)<=2.5; ok['G4']&=abs(z4)<=2.5; ok['G5']&=p5>.003; ok['G6']&=m6<=3
        print('  %s (single pairs spread %.3f times the expected%s)'%(NAME[f],S.spread(m),', errors widened by it' if widen else '')); print('    G2: 28 cells chi2 %.1f for %d less 6, chance %.4f; seven bins %.1f, chance %.4f'%(B['c']/s**2,B['n'],p,B['cj']/s**2,pj))
        if not widen: print('      pull/a0 under 0.3, 1, 3, 10, 30, 100, over: n',B['nj']); print('      mean y',B['my'].round(3)); print('      model ',B['mm'].round(3)); print('      error ',B['ej'].round(3)); print('      '+str(B['z'].T.round(1)).replace('\n','\n      '))
        print('    G3: %.3f +- %.3f against %.3f +- %.3f: %.1f errors'%(*o,z)); print('    G4: near %.3f +- %.3f, far %.3f +- %.3f: %.1f errors'%(b(f,a),st(f,a),b(f,c),st(f,c),z4)); print('    G5: '+', '.join('%.3f +- %.3f'%q for q in zip(bb,ee))+': chance %.3f'%p5); print('    G6: '+'; '.join('%s %s'%(q,v.round(1)) for q,v in g6.items()))
    print('  '+', '.join('%s %s'%(q,'met' if v else 'FAILS') for q,v in ok.items())); return all(ok.values())
allok=checks('checks, by the letter',False); raw=word([b(f,'main') for f in FT],[TOT[f][1] for f in FT]); print('\nTHE WORD: %s%s'%(raw if allok else 'CANNOT TELL','' if allok else ' (a check fails; without the checks the letter gives %s)'%raw))
al2=checks('REMARK, no vote: the same with errors widened by the spread of single pairs',True)
print('\nrows: pairs under the cut (canonical); beta +- error, canonical and alt; word; mass scales A canonical'); oth=[]
for r in R['can']:
    bb=[b(f,r) for f in FT]; ee=[err(f,r) for f in FT]; w=word(bb,ee); us=[q for q in range(4) if 1+q in R['can'][r]['fr']]; bad=any(not .6<=R[f][r]['t'][1+q]<=1.6 for f in FT for q in us); nv=r in NOV or bad
    if w!=raw and not nv: oth.append('%s (%.2f / %.2f: %s)'%(r,*bb,w))
    print('  %-40s %6d  %6.3f +- %.3f  %6.3f +- %.3f  %s%s'%(r,R['can'][r]['n'],bb[0],ee[0],bb[1],ee[1],w,' (no vote%s)'%(', impossible masses' if bad else '') if nv else ''),R['can'][r]['t'][1:5][us].round(2),'' if all(R[f][r]['ok'] for f in FT) else 'NOT SETTLED')
bb=[X[f]['t'][0] for f in FT]; print('  %-40s %6d  %6.3f           %6.3f           (no vote)'%("WBM20's fit with these cuts",X['can']['n'],*bb)); print('\nrows with another word:','; '.join(oth) if oth else 'none'); print(LINE)
if not MU: np.savez(os.path.join(DAT,'second21_read.npz'),beta=[b(f,'main') for f in FT],tot=[TOT[f][1] for f in FT],t=np.array([R[f]['main']['t'] for f in FT]))
