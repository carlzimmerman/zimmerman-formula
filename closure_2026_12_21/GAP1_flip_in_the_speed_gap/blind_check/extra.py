"""Blind check, extras: lighter lenses; colour with the lenses that lost MASS_MED put back; systematics of the colour result; cross shear with shape-noise errors."""
import json
from part2 import *
from scipy.stats import chi2
W=Sample('W'); T=W.T; S=Sample('S'); Q=S.T; L=Sample('L'); U=L.T; ok=np.isfinite(T['med']); fin=np.isfinite(T['m']); out={}
print('--- lighter lenses')
def line(nm,s,q,m,**kw):
    st=s.stack(q,m=m,**kw); o={}
    for f in('can','alt'): v=st.N(f+'_1000'); A=st.A(f+'_1000'); o[f]=dict(v,A=A[0],eA=A[1])
    M=10**st.mm*1.98841e30; sp=[(law.GSI*law.A0[f]*M)**.25/1e3 for f in('can','alt')]
    print('%-34s n %6d <m> %.2f z %.2f speed %.0f/%.0f | DS %s +- %s | N can %.2f [%.2f,%.2f] alt %.2f [%.2f,%.2f] | A can %.2f +- %.2f alt %.2f +- %.2f | p cross %.2g'%(nm,st.n,st.mm,st.z,*sp,np.round(st.ds[RING],1),np.round(st.err[RING],1),*[o['can'][k] for k in('N','lo','hi')],*[o['alt'][k] for k in('N','lo','hi')],o['can']['A'],o['can']['eA'],o['alt']['A'],o['alt']['eA'],C2(st))); out[nm]=dict(o,n=st.n,mean_m=st.mm,speed=sp); return st
for a,b in((9.6,9.9),(9.9,10.2),(10.2,10.4),(10.4,10.6)):
    q=(U['m']>=a)&(U['m']<b); line('all %.1f-%.1f'%(a,b),L,q,U['m'])
    for n,c in(('red',U['ur']>2.2),('blue',U['ur']<=2.2)): line('%s %.1f-%.1f'%(n,a,b),L,q&c,U['m'])
print('--- all lenses with any mass, by colour')
for a,b in((10.6,10.9),(10.9,11.1),(11.1,11.3),(11.3,11.5),(11.5,11.7)):
    q=fin&(T['m']>=a)&(T['m']<b)
    for n,c in(('all',T['ur']>-9),('red',T['ur']>2.2),('blue',T['ur']<=2.2)):
        if (q&c&W.meas).sum()>60: line('%s %.1f-%.1f (MED or BEST)'%(n,a,b),W,q&c,T['m'])
q=ok&(T['ur']<=2.2); line('blue 10.9-11.3 MED',W,q&(T['med']>=10.9)&(T['med']<11.3),T['med']); q=fin&(T['ur']<=2.2); line('blue 10.9-11.3 MED or BEST',W,q&(T['m']>=10.9)&(T['m']<11.3),T['m'])
print('--- colour, variants'); red=T['ur']>2.2; zb=np.floor(T['z']/.05).astype(int)
pair('MED or BEST',W,T['m'],fin&red,fin&~red,10.6,11.3,'red','blue'); pair('MED or BEST, matched in z',W,T['m'],fin&red,fin&~red,10.6,11.3,'red','blue',extra=zb)
pair('MED, no boost',W,T['med'],ok&red,ok&~red,10.6,11.3,'red','blue',boost=False)
Z=Sample('W','_z4'); pair('MED, sources z_l+0.4',Z,T['med'],ok&red,ok&~red,10.6,11.3,'red','blue')
pair('MED, split at 2.0/2.4 (leave the middle out)',W,T['med'],ok&(T['ur']>2.4),ok&(T['ur']<2.0),10.6,11.3,'red','blue')
for n,s in(('north',~T['south']),('south',T['south'])): pair('MED '+n,W,T['med'],ok&red&s,ok&~red&s,10.6,11.3,'red','blue')
# how much must star masses be wrong to erase it: shift blue mass
for d in(0.1,0.2,0.3):
    m2=T['med']+np.where(red,0,-d)*1.0; pair('MED, blue star masses lowered by %.1f dex'%d,W,m2,ok&red,ok&~red,10.6,11.3,'red','blue')
print('--- cross shear with shape-noise errors, 60-250 kpc')
mid=(Q['med']+Q['md'])/2; okS=np.isfinite(Q['med'])&(Q['md']>5); tot=0;nd=0
for nm,s,m,b in(('WIDE',W,T['med'],ok),('DESI mid',S,mid,okS),('DESI LOGMSTAR',S,Q['md'],okS)):
    for a,c in((10.6,10.9),(10.9,11.1),(11.1,11.3),(11.3,11.5),(11.5,11.7)):
        t=s.stack(b&(np.nan_to_num(m)>=a)&(np.nan_to_num(m)<c),m=m); x=np.sum((t.dx[RING]/t.shape[RING])**2); print(nm,a,'cross',np.round(t.dx[RING],1),'shape err',np.round(t.shape[RING],1),'p %.3f'%chi2.sf(x,3),'jack p %.2g'%C2(t)); 
        if nm=='WIDE': tot+=x; nd+=3
print('WIDE all bins p %.3f'%chi2.sf(tot,nd))
# scatter between the two star masses
for a,c in((10.6,10.9),(10.9,11.1),(11.1,11.3),(11.3,11.5)):
    q=okS&Q['central']&(mid>=a)&(mid<c); d=(Q['md']-Q['med'])[q]; print('mass estimates %.1f: DESI-KiDS median %.3f, 16-84 half width %.3f'%(a,np.median(d),(np.percentile(d,84)-np.percentile(d,16))/2),'red median %.3f blue median %.3f'%(np.median(d[Q['ur'][q]>2.2]),np.median(d[Q['ur'][q]<=2.2]) if (Q['ur'][q]<=2.2).any() else np.nan))
out['pairs']={k:v for k,v in res.items()}; json.dump(out,open(HERE+'extra.json','w'),indent=1,default=float)
