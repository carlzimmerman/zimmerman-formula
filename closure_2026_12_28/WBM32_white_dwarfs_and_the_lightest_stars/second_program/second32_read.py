"""WBM32, second program, part 2: the one reading. MADEUP=0 or 1: whole rehearsal on a made-up sky; REAL=1: the real motions.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, glob, sys, numpy as np
import second32_lib as S
from second32_lib import F, O, MY, FT, NAME
np.set_printoptions(linewidth=170,suppress=True); LINE=__doc__.strip().split('\n')[-1]; print(LINE); NS=60
P=S.pairs(); SKY={}; print('G1 made-up skies')
for f in FT:
    for tr in (0,1):
        z=[np.load(q) for q in sorted(glob.glob(os.path.join(MY,'sky_%s_%d_*.npz'%(f,tr))))][:NS]; t=np.array([q['t'] for q in z]); c=np.array([q['chk'] for q in z]); b=t[:,0]; SKY[f,tr]=(len(b),b.mean()-tr,b.std(ddof=1),np.mean([q['er'][0] for q in z]))
        print('  %-9s truth %d: %d skies, miss %+.3f, scatter of one %.3f, stated %.3f; A %s; of these G2 fails %d, G3 %d, G6 %d; spread of single pairs %.3f'%(NAME[f],tr,*SKY[f,tr],t[:,1:3].mean(0).round(3),(c[:,0]<=.003).sum(),(abs(c[:,1])>2.5).sum(),(c[:,2]>3).sum(),c[:,3].mean()))
G1=all(z[0]==NS and abs(z[1])<=.15 for z in SKY.values()); print('  G1','met' if G1 else 'FAILS')
if not G1: raise SystemExit('G1 fails: the real motions are not opened')
MU=os.environ.get('MADEUP')
if MU: tr=int(MU); L,h=S.simset(); u=S.simsky(np.random.default_rng(3290+tr),P,S.loadb('can','main'),'can',tr,L,h); ut,ur=u.T; print('REHEARSAL on a made-up sky, truth',tr)
elif os.environ.get('REAL'):
    k=np.load(os.path.join(S.TAB,'table.npz'))['err']<.15; v=np.load(os.path.join(S.TAB,'locked_motion.npz'))['dv'][k]; ut,ur=np.sum(v*P['tv'],1)/P['vc'],np.sum(v*P['u'],1)/P['vc']; print('THE REAL MOTIONS')
else: raise SystemExit('nothing asked')
assert np.isfinite(ut+ur).all()
R={f:{} for f in FT}; al=P['s']>0; g=P['group']; hv=P['M']>=P['M0']
def go(f,name,Q,k,pri): R[f][name]=S.fit(S.subQ(Q,k),S.sub(P,k),ut[k],ur[k],pri); R[f][name]['k']=k
LAB={'keep10':'KEEP 0.10','keep40':'KEEP 0.40','shorter':'shorter hidden orbits','longer':'longer hidden orbits','q_over_0.3':'mass ratios over 0.3','q_under_0.4':'mass ratios under 0.4','stab35':'stability limit 0.35','stab10':'stability limit 0.10','published':'orbit shapes published','round':'orbits round','long':'orbits long','steeper':'steeper sizes','flatter':'flatter sizes','ordinary':'sizes of ordinary pairs','err100':'errors squared x 1.00','err168':'errors squared x 1.68','err271':'errors squared x 2.71','cut15':'cut at 1.5','cut20':'cut at 2.0','wdhide':'white dwarfs hide stars as others do'}
NOV=(LAB['err271'],LAB['wdhide'])
for f in FT:
    x=P['x'][f]; Q=S.loadb(f,'main'); pri=S.prior(f); go(f,'main',Q,al,pri)
    for r,l in LAB.items(): go(f,l,S.loadb(f,r),al,pri)
    go(f,'signs held loosely',Q,al,S.prior(f,'loose')); go(f,'signs dropped',Q,al,S.prior(f,'dropped'))
    for l,k in {'W alone':g==0,'L alone':g==1,'error under 0.10':P['sig']<.10,'RUWE under 1.05':P['ruwe']<1.05,'RUWE under 1.02':P['ruwe']<1.02,'near (under 150 pc)':P['d']<150,'far':P['d']>=150,'heavy half':hv,'light half':~hv,'without 1 to 6 a0':(x<1)|(x>6),'under 15 thousand au':P['s']<15,'over 1 thousand au':P['s']>1}.items(): go(f,l,Q,k,pri)
b=lambda f,r: R[f][r]['t'][0]; TOT={}
for f in FT:
    m=R[f]['main']; t,e=m['t'],m['er']; sc=max(np.sqrt((SKY[f,0][2]**2+SKY[f,1][2]**2)/2),e[0]); hd=lambda p,q: abs(b(f,p)-b(f,q))/2; rg=lambda *n: np.ptp([b(f,r) for r in n])/2
    sy={'scatter':sc,'KEEP':hd('KEEP 0.10','KEEP 0.40'),'hidden orbits':hd('shorter hidden orbits','longer hidden orbits'),'mass ratios':hd('mass ratios over 0.3','mass ratios under 0.4'),'stability':hd('stability limit 0.35','stability limit 0.10'),'sizes':hd('steeper sizes','flatter sizes'),'errors squared':hd('errors squared x 1.68','errors squared x 1.00'),'cut':hd('cut at 1.5','cut at 2.0'),'orbit shapes':rg('main','orbit shapes published','orbits round','orbits long'),'use of the signs':rg('main','signs held loosely','signs dropped'),'miss':max(abs(SKY[f,0][1]),abs(SKY[f,1][1])),'floor':.05}
    TOT[f]=(sc,np.sqrt(sum(z*z for z in sy.values()))); wk=P['x'][f]<1; T=TOT[f][1]
    print('\n==== %s: %d pairs, %d under the cut, %d under a0'%(NAME[f],len(g),m['n'],(wk&m['inn']).sum())); print('beta = %.3f, stated by the fit +- %.3f, total error %.3f: %.1f errors from Newton (0), %.1f from the law (1)'%(t[0],e[0],T,abs(t[0])/T,abs(1-t[0])/T)); print('  error pieces: '+'; '.join('%s %.3f'%q for q in sy.items()))
    print('  '+'; '.join('%s %.2f +- %.2f'%(S.PN[q],t[q],e[q]) for q in m['fr'][1:])); hs=S.loadb(f,'main')['h']
    print('  share with a hidden star, W and L: %s, under a0 %s; census %s; fast pairs seen / foretold, W %d / %.1f, L %d / %.1f'%(np.array([m['f'][g==q].mean() for q in (0,1)]).round(3),np.array([m['f'][(g==q)&wk].mean() for q in (0,1)]).round(3),np.array([hs[g==q].mean() for q in (0,1)]).round(3),m['No'][:9].sum(),m['Mu'][:9].sum(),m['No'][9:].sum(),m['Mu'][9:].sum()))
def st(f,r): return R[f][r]['er'][0]*TOT[f][0]/R[f]['main']['er'][0]
def err(f,r): s,T=TOT[f]; q=R[f][r]['er'][0]/R[f]['main']['er'][0]; return np.sqrt(T**2+max(0,q*q-1)*s**2)
def word(bb,ee):
    D0=[abs(x)/y for x,y in zip(bb,ee)]; D1=[abs(1-x)/y for x,y in zip(bb,ee)]; cap=min(1/y for y in ee)<3.5
    for nm,a,c in (('NEWTON',D0,D1),('THE BOOST',D1,D0)):
        if max(a)<=2 and min(c)>=2: return ('FAVOURS ' if min(c)>=3 and not cap else 'LEANS ')+nm
    return 'CANNOT TELL'
ok=dict(G1=G1,G2=True,G3=True,G4=True,G5=True,G6=True,G7=True); print('\nchecks')
for f in FT:
    m=R[f]['main']; x=P['x'][f]; B=S.g2(m,P,x); o,z=S.g3(m,P,x); s6=S.g6(m,P,x); m6=max(np.abs(v).max() for v in s6.values()); d2=lambda a,c: (b(f,a)-b(f,c))/np.hypot(st(f,a),st(f,c)); z4,z5=d2('near (under 150 pc)','far'),d2('W alone','L alone'); A=m['t'][1:3]
    ok['G2']&=B['p']>.003; ok['G3']&=abs(z)<=2.5; ok['G4']&=abs(z4)<=2.5; ok['G5']&=abs(z5)<=2.5; ok['G6']&=m6<=3; ok['G7']&=bool(((A>=.75)&(A<=1.3)).all())
    print('  %s (single pairs spread %.3f times the expected)\n    G2: chi2 %.1f for %d, chance %.4f; bins under 1, 3, 10, 30, 100, over; W: %s, L: %s (errors); pairs W %s, L %s'%(NAME[f],S.S21.spread(m),B['c'],B['df'],B['p'],B['z'][:,0].round(1),B['z'][:,1].round(1),B['n'][:,0],B['n'][:,1]))
    print('    mean y / model, W %s / %s; L %s / %s'%(B['y'][:,0].round(2),B['my'][:,0].round(2),B['y'][:,1].round(2),B['my'][:,1].round(2)))
    print('    G3: %.1f errors; G4: near %.2f +- %.2f, far %.2f +- %.2f: %.1f; G5: W %.2f +- %.2f, L %.2f +- %.2f: %.1f; G6: %s; G7: %s'%(z,b(f,'near (under 150 pc)'),st(f,'near (under 150 pc)'),b(f,'far'),st(f,'far'),z4,b(f,'W alone'),st(f,'W alone'),b(f,'L alone'),st(f,'L alone'),z5,'; '.join('%s %s'%(q,np.round(v,1)) for q,v in s6.items()),A.round(3)))
print('  '+', '.join('%s %s'%(q,'met' if v else 'FAILS') for q,v in ok.items())); allok=all(ok.values()); raw=word([b(f,'main') for f in FT],[TOT[f][1] for f in FT]); rows=[]; oth=[]
for r in R['can']:
    bb=[b(f,r) for f in FT]; ee=[err(f,r) for f in FT]; w=word(bb,ee); us=[q for q in (0,1) if 1+q in R['can'][r]['fr']]; bad=any(not .6<=R[f][r]['t'][1+q]<=1.6 for f in FT for q in us); nv=r in NOV or bad
    if w!=raw and not nv: oth.append('%s (%.2f / %.2f: %s)'%(r,*bb,w))
    rows.append('  %-36s %6d  %6.3f +- %.3f  %6.3f +- %.3f  %s%s %s%s'%(r,R['can'][r]['n'],bb[0],ee[0],bb[1],ee[1],w,' (no vote%s)'%(', impossible masses' if bad else '') if nv else '',R['can'][r]['t'][1:3][us].round(2),'' if all(R[f][r]['ok'] for f in FT) else ' NOT SETTLED'))
print('\nTHE WORD OF PART 2: %s%s'%(raw if allok else 'CANNOT TELL',(', FRAGILE' if oth else '') if allok else ' (a check fails; without the checks the letter gives %s%s)'%(raw,', FRAGILE' if oth else '')))
print('rows: pairs under the cut; beta +- error, canonical and alt; word; mass scales'); print('\n'.join(rows)); print('voting rows with another word (%d of %d):'%(len(oth),len(rows)-1),'; '.join(oth) if oth else 'none')
if allok:
    for f,(b0,e0,s0) in zip(FT,((.30,.25,.11),(.24,.22,.11))): e1,s1=TOT[f][1],TOT[f][0]; w0,w1=1/e0**2,1/e1**2; W=w0+w1; print('  joined with the older line, no word: %s %.2f +- %.2f'%(NAME[f],(w0*b0+w1*b(f,'main'))/W,np.sqrt((w0*s0)**2+(w1*s1)**2+(w0*np.sqrt(e0**2-s0**2)+w1*np.sqrt(e1**2-s1**2))**2)/W))
print(LINE)
