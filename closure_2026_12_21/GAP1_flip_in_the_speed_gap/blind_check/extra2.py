"""Blind check, extras 2: the odd cross-shear value; colour with shifted star masses; DESI colour with all matched lenses; shape by colour; random points."""
from part2 import *
import part2
from scipy.stats import chi2
W=Sample('W'); T=W.T; S=Sample('S'); Q=S.T; ok=np.isfinite(T['med']); fin=np.isfinite(T['m']); red=T['ur']>2.2; m=T['m']
print('--- cross shear, red lenses with any mass, all rings (30..1600 kpc)')
bn=(10.6,10.9,11.1,11.3,11.5); tot=0
for a,c in zip(bn[:-1],bn[1:]):
    for n,cc in(('red',red),('blue',~red)):
        for sn,sk in(('N+S',fin),('north',fin&~T['south']),('south',fin&T['south'])):
            t=W.stack(sk&cc&(m>=a)&(m<c),m=m); x=np.sum((t.dx/np.maximum(t.shape,0))[RING]**2)
            if sn=='N+S': tot+=x
            print('%.1f %-4s %-5s'%(a,n,sn),'cross/shape-err',np.round(t.dx/t.shape,1),'p(3 rings) %.4f'%chi2.sf(x,3),'jack %.2g'%C2(t))
print('eight colour-mass bins together: chi2 %.1f/24 p %.4f'%(tot,chi2.sf(tot,24)))
print('--- MED or BEST, blue star masses lowered')
for d in(0.1,0.15,0.2,0.3): pair('any mass, blue -%.2f dex'%d,W,m-np.where(red,0,d),fin&red,fin&~red,10.6,11.3,'red','blue')
print('--- DESI, all matched, LOGMSTAR; by mass')
r=Q['ur']>2.2; g=Q['md']>5
pair('DESI all',S,Q['md'],g&r,g&~r,10.6,11.3,'red','blue')
for a,c in((10.6,10.9),(10.9,11.1),(11.1,11.3),(11.3,11.5)): pair('DESI all',S,Q['md'],g&r,g&~r,a,c,'red','blue')
b=g&r; 
print('--- company, DESI all matched, LOGMSTAR, r<18.2'); b=g&(Q['r']<18.2); al=Q['alone']
for lo,hi in((10.6,11.3),(11.3,12.2)): pair('DESI all company/alone',S,Q['md'],b&~al,b&al,lo,hi,'company','alone')
print('--- random points, all rings, all lenses of the 10.6-11.7 bins')
for n,s,q in(('WIDE',W,ok&(T['med']>=10.6)&(T['med']<11.7)),('DESI',S,(np.nan_to_num(Q['med'])>=10.6)&(Q['med']<11.7))):
    t=s.stack(q,m=np.where(np.isfinite(s.T['med']),s.T['med'],11.)); e=np.sqrt(np.diag(t.covr)); print(n,'random tangential',np.round(t.rd,2),'+-',np.round(e,2),'chi2 of three rings %.1f p %.2f'%(t.chi_rand(),chi2.sf(t.chi_rand(),3)),'| random cross',np.round(t.rx,2))
json.dump(part2.res,open(HERE+'extra2.json','w'),indent=1,default=float)
