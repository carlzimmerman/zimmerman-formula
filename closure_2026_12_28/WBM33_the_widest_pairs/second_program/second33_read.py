"""WBM33, second program: the one reading, all rows, checks and the word. MADEUP=0 or 1: whole rehearsal on a made-up sky; REAL=1: the real motions.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, glob, time, numpy as np
import second33_lib as S
from second33_lib import FT, NAME, MY, PN
t0=time.time(); np.set_printoptions(linewidth=170,suppress=True); LINE=__doc__.strip().split('\n')[-1]; print(LINE); NS=50
P=S.pairs(); w=S.mixw(P); n=len(P['s']); SKY={}; print('G1 made-up skies')
for f in FT:
    for tr in (0,1):
        z=[np.load(q) for q in sorted(glob.glob(os.path.join(MY,'sky_%s_%d_*.npz'%(f,tr))))][:NS]; b=np.array([q['t'][0] for q in z]); s=np.array([q['s'][0] for q in z]); SKY[f,tr]=(len(b),b.mean()-tr,b.std(ddof=1),np.mean([q['er'][0] for q in z]),s.mean()-tr,s.std(ddof=1),(b-s).std(ddof=1))
        print('  %-9s truth %d: %d skies; MAIN misses by %+.3f, scatter of one %.3f, stated %.3f; SUM misses by %+.3f, scatter %.3f; difference scatters %.3f'%(NAME[f],tr,*SKY[f,tr]))
G1=all(v[0]==NS and abs(v[1])<=.15 for v in SKY.values()); print('  G1','met' if G1 else 'FAILS')
if not G1: raise SystemExit('G1 fails: the real motions are not opened')
X0=S.fixed(P,'main'); MU=os.environ.get('MADEUP'); REAL=os.environ.get('REAL')
if MU: tr=int(MU); U,_=S.sky(np.random.default_rng(3390+tr),P,X0,'can',tr,S.prior('can')[0]); print('REHEARSAL on a made-up sky (canonical), truth',tr)
elif REAL: v=np.load(os.path.join(S.TAB,'locked_motion.npz'))['dv']; U=np.c_[np.sum(v*P['tv'],1),np.sum(v*P['u'],1)]/P['vc'][:,None]; print('THE REAL MOTIONS')
else: raise SystemExit('nothing asked')
assert np.isfinite(U).all(); ins=S.inside(P,np.arange(n),U); print('outside the finder\'s limit as I have it: %d of %d'%((~ins).sum(),n))
def cut(L,k):
    M=object.__new__(S.Like); M.__dict__.update(L.__dict__); M.P=S.sub(L.P,k); M.h,M.B,M.area=L.h[k],L.B[k],L.area[k]; M.T=[(v[k],d[k],g) for v,d,g in L.T]; M.n=int(k.sum()); M.r=np.arange(M.n); return M
R={f:{} for f in FT}; SUM={}; G2={}
HID=dict(keep10='KEEP 0.10',keep40='KEEP 0.40',shorter='shorter hidden orbits',longer='longer hidden orbits',heavy='mass ratios over 0.3',light='mass ratios under 0.4',stab35='stability limit 0.35',stab10='stability limit 0.10',err100='errors squared x 1.00',err134='errors squared x 1.34')
SIZ=dict(steep='steeper sizes',flat='flatter sizes',short='sizes end at 120',far='sizes end at 1000')
md,mM=np.median(P['d']),np.median(P['M']); HALF={'near half':P['d']<md,'far half':P['d']>=md,'RUWE under 1.05':P['ruwe']<1.05,'RUWE 1.05 and over':P['ruwe']>=1.05,'heavy half':P['M']>=mM,'light half':P['M']<mM,'error under 0.08':P['sig']<.08,'under 40 thousand au':P['s']<40,'over 40 thousand au':P['s']>=40}
for f in FT:
    B=S.boost(P['s'],P['M'],f); pr=S.prior(f); names=['main']+list(SIZ); Ts=[S.orb(f,q) for q in names]; D=S.dens(P,X0,Ts,w,U); go=lambda nm,L,pri: R[f].__setitem__(nm,dict(S.fit(L,pri,(.1,.9)),n=L.n))
    for q,T,d in zip(names,Ts,D):
        L=S.Like(P,X0,d,S.accept(P,X0,T,w),B)
        if q=='main': L0,ac0,d0=L,S.accept(P,X0,T,w),d
        go(SIZ.get(q,'main'),L,pr)
    z=np.load(S.cachefile(f)); SUM[f]=S.sumfit(P,X0,z,U,f,pr)
    for m in (.97,1.03,.94,1.06): go('masses x %.2f'%m,S.Like(P,X0,d0,ac0,B,mass=m),pr)
    for nm,k in HALF.items(): go(nm,cut(L0,k),pr)
    go('signs held loosely',L0,S.prior(f,'loose')); go('signs dropped',L0,S.prior(f,'dropped')); go('number of hidden stars free',L0,S.prior(f,a='free'))
    for a in (.84,1.17): go('stretch %.2f'%a,L0,S.prior(f,alpha=(a,0.)))
    go('stretch free',L0,S.prior(f,alpha=(1.,np.inf))); go('no strangers',L0,S.prior(f,strangers=(0.,0.))); go('ten strangers',L0,S.prior(f,strangers=(10.,0.)))
    for q,nm in HID.items(): X=S.fixed(P,q); go(nm,S.Like(P,X,S.dens(P,X,[Ts[0]],w,U)[0],S.accept(P,X,Ts[0],w),B),pr)
    m=R[f]['main']; m['F']=S.share(X0['h'],P,m['t']); G2[f]=S.g2(np.random.default_rng(77),P,X0,f,m['t'],U); print(f,'done t=%.0fs'%(time.time()-t0),flush=True)
b=lambda f,r: R[f][r]['t'][0]; TOT={}; rms=lambda f,i: np.sqrt((SKY[f,0][i]**2+SKY[f,1][i]**2)/2)
for f in FT:
    m=R[f]['main']; t,e=m['t'],m['er']; sc=max(rms(f,2),e[0]); hd=lambda p,q: abs(b(f,p)-b(f,q))/2
    sy={'scatter':sc,'KEEP':hd('KEEP 0.10','KEEP 0.40'),'hidden orbits':hd('shorter hidden orbits','longer hidden orbits'),'mass ratios':hd('mass ratios over 0.3','mass ratios under 0.4'),'stability':hd('stability limit 0.35','stability limit 0.10'),'steeper, flatter':hd('steeper sizes','flatter sizes'),'end of sizes':hd('sizes end at 120','sizes end at 1000'),'errors squared':hd('errors squared x 1.00','errors squared x 1.34'),'masses':hd('masses x 0.97','masses x 1.03'),'use of the signs':np.ptp([b(f,r) for r in ('main','signs held loosely','signs dropped')])/2,'miss':max(abs(SKY[f,0][1]),abs(SKY[f,1][1])),'form':.05}
    T=np.sqrt(sum(v*v for v in sy.values())); TOT[f]=(sc,T); print('\n==== %s: beta = %.3f, stated by the fit +- %.3f, total error %.3f: %.1f errors from Newton (0), %.1f from the law (1); the two laws lie %.1f apart'%(NAME[f],t[0],e[0],T,abs(t[0])/T,abs(1-t[0])/T,1/T)); print('  error pieces: '+'; '.join('%s %.3f'%q for q in sy.items()))
    print('  '+'; '.join('%s %.2f +- %.2f'%(PN[q],t[q],e[q]) for q in m['fr'][1:])); print('  share with a hidden star: %.3f (census %.3f); SUM %.3f, %d pairs over 1.7'%(m['F'].mean(),X0['h'].mean(),SUM[f][0][0],SUM[f][2]))
def st(f,r): return R[f][r]['er'][0]*max(1,TOT[f][0]/R[f]['main']['er'][0])
def err(f,r): s,T=TOT[f]; q=(rms(f,5)/s) if r=='SUM' else R[f][r]['er'][0]/R[f]['main']['er'][0]; return np.sqrt(T**2+max(0,q*q-1)*s**2)
def word(bb,ee):
    D0=[abs(x)/y for x,y in zip(bb,ee)]; D1=[abs(1-x)/y for x,y in zip(bb,ee)]; cap=min(1/y for y in ee)<3.5
    for nm,a,c in (('NEWTON',D0,D1),('THE BOOST',D1,D0)):
        if max(a)<=2 and min(c)>=2: return ('FAVOURS ' if min(c)>=3 and not cap else 'LEANS ')+nm
    return 'CANNOT TELL'
ok=dict(G1=G1,G2=True,G3=True,G4=True,G5=True,G6=True,G7=True); print('\nchecks')
for f in FT:
    m=R[f]['main']; g=G2[f]; z3=(m['t'][0]-SUM[f][0][0])/rms(f,6); d2=lambda a,c: (b(f,a)-b(f,c))/np.hypot(st(f,a),st(f,c)); z4,z5,z6=d2('near half','far half'),d2('RUWE under 1.05','RUWE 1.05 and over'),d2('heavy half','light half'); da=m['t'][2]-S.prior(f)[0][2]; d1=m['t'][1]-1
    ok['G2']&=g['p']>.003; ok['G3']&=abs(z3)<=2.5; ok['G4']&=abs(z4)<=2.5; ok['G5']&=abs(z5)<=3; ok['G6']&=abs(z6)<=2.5; ok['G7']&=abs(d1)<=.7 and abs(da)<=1.2
    pr_=lambda *q: ', '.join('%s %.2f +- %.2f'%(r,b(f,r),st(f,r)) for r in q)
    print('  %s: G2 deviance %.1f, made-up skies %.1f, chance %.4f; G3 %.1f; G4 %.1f (%s); G5 %.1f (%s); G6 %.1f (%s); G7 stretch %+.2f from 1.0, log odds %+.2f from the told %.2f'%(NAME[f],g['chi'],g['mean'],g['p'],z3,z4,pr_('near half','far half'),z5,pr_('RUWE under 1.05','RUWE 1.05 and over'),z6,pr_('heavy half','light half'),d1,da,S.prior(f)[0][2]))
    o,q=g['o'].reshape(-1,3),g['m'].reshape(-1,3); print('    pairs by speed (edges %s): %s, foretold %s; by direction (0 to 30, 60, 90 degrees from the line): %s, foretold %s'%(S.SE[1:-1],o.sum(1),q.sum(1).round(1),o.sum(0),q.sum(0).round(1)))
print('  '+', '.join('%s %s'%(q,'met' if v else 'FAILS') for q,v in ok.items())); allok=all(ok.values()); raw=word([b(f,'main') for f in FT],[TOT[f][1] for f in FT]); rows=[]; oth=[]
for r in list(R['can'])+['SUM']:
    if r in ('masses x 0.97','masses x 1.03'): continue
    bb=[SUM[f][0][0] if r=='SUM' else b(f,r) for f in FT]; ee=[err(f,r) for f in FT]; q=word(bb,ee)
    if q!=raw: oth.append('%s (%.2f / %.2f: %s)'%(r,*bb,q))
    rows.append('  %-28s %4d  %6.3f +- %.3f  %6.3f +- %.3f  %s%s'%(r,R['can'][r]['n'] if r!='SUM' else n,bb[0],ee[0],bb[1],ee[1],q,'' if r=='SUM' else '  stretch %.2f, a %.2f%s'%(R['can'][r]['t'][1],R['can'][r]['t'][2],'' if all(R[f][r]['ok'] for f in FT) else ' NOT SETTLED')))
print('\nTHE WORD: %s%s'%(raw if allok else 'CANNOT TELL',(', FRAGILE' if oth else '') if allok else ' (a check fails; without the checks the letter gives %s%s)'%(raw,', FRAGILE' if oth else '')))
print('rows: pairs; beta +- error, canonical and alt; word'); print('\n'.join(rows)); print('rows with another word (%d of %d):'%(len(oth),len(rows)-1),'; '.join(oth) if oth else 'none')
for f,o1,o2 in zip(FT,((.01,.27,.18),(.01,.23,.17)),((.30,.25,.11),(.24,.22,.11))):
    A=np.array([(b(f,'main'),TOT[f][1],TOT[f][0]),o1,o2]); W=1/A[:,1]**2; W/=W.sum(); print('  joined with WBM32 and the older line, no word%s: %s %.2f +- %.2f'%('' if allok else ' (a check fails: not to be used)',NAME[f],W@A[:,0],np.sqrt(np.sum((W*A[:,2])**2)+np.sum(W*np.sqrt(A[:,1]**2-A[:,2]**2))**2)))
print('t=%.0fs'%(time.time()-t0)); print(LINE)
