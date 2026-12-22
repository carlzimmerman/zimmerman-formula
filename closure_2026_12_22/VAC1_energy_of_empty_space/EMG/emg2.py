"""EMG part 2: errors, exponents, freeze-out, choices, redshift, dwarfs, clusters. Imports emg.py."""
from emg import *
ref=Cosmo(); base=dict(om=0.315*0.674**2,ob=0.0224,ov=0.685*0.674**2,As=2.1e-9,ns=0.965,C=650.,f=0.02)
def mk(**k): d=dict(base); d.update(k); return Cosmo(**d)
print('A. INPUT ERRORS (d log10 a0 for one error of each input)')
tot={k:0 for k in 'EFC'}
inp=[('A_s 1.5%',dict(As=2.1e-9*1.015),{}),('tilt 0.004',dict(ns=0.969),{}),('matter 1%',dict(om=base['om']*1.01),{}),('ordinary 1%',dict(ob=0.0224*1.01),{}),
 ('transfer fit (sigma -3%)',dict(As=2.1e-9*0.94),{}),('C 650 -> 550',dict(C=550.),{}),('f 0.02 -> 0.01',dict(f=0.01),{}),('spin 0.05 -> 0.035',{},dict(lam=0.035))]
b={k:np.log10(summ(ref,k)[0]) for k in 'EFC'}
for n,cd,rd in inp:
    co=mk(**cd); d={k:np.log10(summ(co,k,**rd)[0])-b[k] for k in 'EFC'}
    for k in d: tot[k]+=d[k]**2
    print(f'  {n:26s}',' '.join(f'{k} {d[k]:+.4f}' for k in 'EFC'))
for k in 'EFC': e=tot[k]**.5; a=10**b[k]; print(f'  {k}: total {e:.3f} dex; kappa {kap(a)[0]:.3f} +- {kap(a)[0]*e*2.303:.3f} / {kap(a)[1]:.3f} +- {kap(a)[1]*e*2.303:.3f}')
print('B. CHOICES (kappa canonical; slope)')
for n,rd in [('as chosen',{}),('contraction full',dict(contr=1.0)),('contraction half',dict(contr=0.5)),('all gas cools',dict(eps=1.0)),('share 0.2',dict(eps=0.2)),('share 0.1',dict(eps=0.1)),('share 0.05',dict(eps=0.05))]:
    o=[]
    for k in 'EF': q=summ(ref,k,**rd); o.append('%s %.3f (%+.2f, %d of 5)'%(k,kap(q[0])[0],q[1],q[3]))
    print(f'  {n:18s}',' '.join(o))
print('C. HOW KAPPA MOVES. exponent p in a0 ~ X^p, reading C at 1e12, then kappa')
M=1e12
def C(co,a=1.0,M=M): return readings(co,M,a,eps=0.2)['C']
def p(fn,x=1.05): return np.log(fn(x)/fn(1/x))/np.log(x)/2
kv=lambda a,co:a/(c*np.sqrt(G*co.rv))
f1=lambda x:C(mk(ov=base['ov']*x)); print(f'  vacuum energy, now (same matter temperature): a0 {p(f1):+.3f}, kappa {p(f1)-.5:+.3f}')
f2=lambda x:C(mk(ov=base['ov']*x),a=x**(-1/3)); print(f'  vacuum energy, at the same dark share: a0 {p(f2):+.3f}, kappa {p(f2)-.5:+.3f}')
f3=lambda x:C(mk(As=base['As']*x)); print(f'  ripple strength A_s: a0 and kappa {p(f3):+.3f}')
f4=lambda x:C(mk(ob=base['ob']*x)); print(f'  ordinary share, reading C: {p(f4):+.3f}')
f5=lambda x:readings(mk(ob=base['ob']*x),M,eps=0.2)['F']; f6=lambda x:readings(mk(ob=base['ob']*x),M,eps=0.2)['E']; print(f'  ordinary share, reading F {p(f5):+.3f}, reading E {p(f6):+.3f}')
f7=lambda x:C(mk(om=base['om']*x,ob=base['ob']*x)); print(f'  matter density at fixed temperature: {p(f7):+.3f}')
print('  vacuum energy times:   ',' '.join(f'{x:g}: kappa {kv(C(mk(ov=base["ov"]*x)),mk(ov=base["ov"]*x)):.3f}' for x in (1e-4,.01,.1,1,3,10)))
print('  the same at equal share',' '.join(f'{x:g}: kappa {kv(C(mk(ov=base["ov"]*x),x**(-1/3)),mk(ov=base["ov"]*x)):.3f}' for x in (1e-4,.01,.1,1,3,10)))
print('  epoch a =              ',' '.join(f'{a:g}: a0 {C(ref,a):.2e} kappa {kv(C(ref,a),ref):.3f}' for a in (.2,1/3,.5,1,2,4,20)))
print('D. WHY NEARLY ONE PULL: a0_C(M), local slope of the ripples n, slope expected -(n+2)/3 at fixed formation')
for lm in (6,8,9,10,11,12,13,14,15):
    m=10.**lm; n=-3-6*(np.log(ref.sig(m*1.3))-np.log(ref.sig(m/1.3)))/np.log(1.69); g=C(ref,M=m); s=np.log(C(ref,M=m*1.3)/C(ref,M=m/1.3))/np.log(1.69)
    cc=ref.conc(m); r2,rs,ps=ref.halo(m,cc); rho=4*np.pi*ps*mN(1.)/(4*np.pi/3); V=np.sqrt(gN(rs,rs,ps)*rs); af=(ref.rm/(rho/650-ref.rv))**(1/3) if rho/650>ref.rv else np.nan
    print(f'  1e{lm:<2d} n {n:+.2f} -(n+2)/3 {-(n+2)/3:+.2f} | a0 {g:.2e} slope {s:+.2f} kappa {kap(g)[0]:.3f} | formed z {1/af-1:.2f}, density/(C vac) {rho/650/ref.rv:.2f}, V {V/1e3:.0f} km/s, kappa=2.591*sqrt(4pi/3*dens/vac)*V/c {0.93*2.5915*np.sqrt(4*np.pi/3*rho/ref.rv)*V/c:.3f}')
print('E. THE LAST HALOS: mass at which sigma D(infinity) = 1.686; does the freeze-out give a pure number?')
for x in (.25,.5,1,2,4):
    co=mk(As=base['As']*x); Di=co.Da(1e3); lm=np.interp(-1.686/Di,-co.sg,co.lM); m=10**lm
    cc=co.conc(m,20.); g=C(co,20.,m); r2,rs,ps=co.halo(m,cc,20.); print(f'  A_s x {x:<4g}: last mass 1e{lm:.2f}, c {cc:.2f}, kappa {kv(g,co):.3f}, density inside r_s / vacuum {3*ps*mN(1.)/co.rv:.0f}')
print('F. PAST AND FUTURE, versions 1 (cooling)')
for z in (0,1,2):
    a=1/(1+z); print(f'  z {z}:',' '.join(f'1e{lm}: C {readings(ref,10**lm,a)["C"]:.2e} E {readings(ref,10**lm,a)["E"]:.2e} F {readings(ref,10**lm,a)["F"]:.2e};' for lm in (11.5,12.)))
print('G. SHAPE at 1e12: extra pull against ordinary pull; form B with a0 = reading E. Two discs')
for nm,k in (('version 1 (share 0.66, spin 0.05)',{}),('share 0.2, spin 0.02',dict(eps=.2,lam=.02))):
    R=readings(ref,1e12,**k); r=np.logspace(np.log10(.5),np.log10(12),8)*R['Rd']; gb=gD(r,R['Mb'],R['Rd']); gh=(1-R['eps']*ref.fb)*gN(r,R['rs'],R['ps']); aE=R['E']; f=(-gb+np.sqrt(gb**2+4*gb*aE))/2
    print(f'  {nm}: a0(E) {aE:.2e}, ceiling/a0(E) {R["C"]/aE:.2f} (form B: 1), F/E {R["F"]/aE:.2f}')
    for j in range(8): print(f'   r/Rd {r[j]/R["Rd"]:5.2f} b/a0 {gb[j]/aE:.3f} halo/a0 {gh[j]/aE:.3f} form B wants {f[j]/aE:.3f}; total off by {np.log10((gb[j]+gh[j])/(gb[j]+f[j])):+.3f} dex')
