"""Blind check: do the photometric 'central' and 'alone' rules pick empty lines of sight?
Every random point carries a lens's redshift and absolute magnitude; run the same neighbour rule on it."""
import json
from stacklib import *
W=Sample('W'); T=W.T; nb=np.load(TMP+'nb.npz'); out={}
R=[np.load(TMP+f'rand_W_{r}.npz') for r in('north','south')]; ra=np.concatenate([q['ra'] for q in R]); dec=np.concatenate([q['dec'] for q in R]); own=W.own
best,cnt=neigh(ra,dec,T['z'][own],T['Mr'][own],-np.ones(len(ra),int),nb['ra'],nb['dec'],nb['z'],nb['Mr'],np.arange(len(nb['ra'])),0.04)
np.save(TMP+'rbest_W.npy',best)
ok=np.isfinite(T['med']); m=np.nan_to_num(T['med'])
def rs(mask):   # shear round random points
    o=W.ro[mask]; p=W.rp[mask]; A=np.stack([[np.bincount(p,o[:,k,j],minlength=40) for j in range(5)] for k in range(NR)],1).T  # 40,NR,5 after transpose fix
    A=np.zeros((40,NR,5)); np.add.at(A,p,o); S=A.sum(0); f=lambda B:B[:,1]/B[:,0]; J=np.array([f(S-A[k]) for k in range(40)]); d=J-J.mean(0); return f(S),np.sqrt(39/40*(d**2).sum(0)),np.sqrt(S[:,4])/S[:,0]
for nm,l in(('all WIDE centrals 10.6-11.1',ok&(m>=10.6)&(m<11.1)),('WIDE centrals 11.1-11.3',ok&(m>=11.1)&(m<11.3)),('WIDE centrals >11.3',ok&(m>=11.3)),('r<18.7, 10.6-11.3',ok&(T['r']<18.7)&(m>=10.6)&(m<11.3)),('r<18.7, >11.3',ok&(T['r']<18.7)&(m>=11.3))):
    q=l[own]; pc=(best[q]>0).mean(); pa=(best[q]>1.3072).mean(); la=(T['best'][l&W.meas]>1.3072).mean()
    print(nm,'| random points passing the central rule %.3f, the alone rule %.3f | lenses (already central) alone %.3f | random central points that are also alone %.3f'%(pc,pa,la,(best[q]>1.3072).mean()/pc))
    out[nm]=dict(rand_central=pc,rand_alone=pa,lens_alone=la,rand_alone_given_central=pa/pc)
    for k,s in(('all randoms',q),('randoms passing central',q&(best>0)),('randoms failing central',q&(best<=0)),('randoms passing alone',q&(best>1.3072)),('randoms central, not alone',q&(best>0)&(best<=1.3072))):
        a,e,sh=rs(s); print('    %-28s n %7d  DS 60-250: %s +- %s  | 250-1600: %s +- %s'%(k,s.sum(),np.round(a[1:4],1),np.round(e[1:4],1),np.round(a[4:],2),np.round(e[4:],2)))
        out[nm][k]=dict(ds=a.tolist(),err=e.tolist())
print('N with the random points put through the same central rule')
for a,b in((10.6,10.9),(10.9,11.1),(11.1,11.3),(11.3,11.5),(11.5,11.7)):
    q=ok&(m>=a)&(m<b)
    s1=W.stack(q,m=T['med']); rm=best>0
    s2=W.stack(q,m=T['med'],rmask=rm); s2b=W.stack(q,m=T['med'],rmask=rm,boost=False); v,u,x=[s.N('can_1000') for s in(s1,s2,s2b)]
    print('  %.1f plain N %.2f [%.2f,%.2f] ; same-rule randoms N %.2f [%.2f,%.2f] ; same, no boost %.2f | boost %s'%(a,v['N'],v['lo'],v['hi'],u['N'],u['lo'],u['hi'],x['N'],np.round(s2.boost[RING],3)))
    out['same_rule_randoms_%.1f'%a]=dict(plain=v,same=u)
# company with randoms put through the same rule
b=ok&(T['r']<18.7)&(m>=10.6)&(m<11.3)
for nm,l,rm in(('alone',T['alone'],best>1.3072),('company',~T['alone'],(best>0)&(best<=1.3072))):
    s=W.stack(b&l,m=T['med'],rmask=rm); A=s.A('can_1000'); print(nm,'same-rule randoms: A %.2f +- %.2f'%A[:2],'DS',np.round(s.ds[RING],1),np.round(s.err[RING],1))
# purity against measured redshifts
S=np.load(TMP+'S.npz'); q=S['central']&(S['r']<18.2)&(S['med']>=10.6)&(S['med']<11.3)
sa=S['best']>1.3072; pa=S['pbest']>1.3072; pc=S['pbest']>0
print('DESI centrals r<18.2 10.6-11.3:',q.sum(),'alone by redshift',(q&sa).sum(),'| of these alone by photometry',(q&sa&pa).sum(),'| alone by photometry',(q&pa).sum(),'of which alone by redshift',(q&sa&pa).sum())
print('   in company by redshift',(q&~sa).sum(),'| in company by photometry',(q&~pa).sum(),'of which in company by redshift',(q&~sa&~pa).sum())
q2=(S['med']>=10.6)&(S['med']<11.3); c=S['central']; print('all DESI-matched 10.6-11.3:',q2.sum(),'central by redshift',(q2&c).sum(),'central by photometry',(q2&pc).sum(),'both',(q2&c&pc).sum(),'-> purity of the photometric rule %.3f, completeness %.3f'%((q2&c&pc).sum()/(q2&pc).sum(),(q2&c&pc).sum()/(q2&c).sum()))
q3=S['med']>=11.3; print('above 11.3:',q3.sum(),'central by redshift',(q3&c).sum(),'photometric purity %.3f completeness %.3f'%((q3&c&pc).sum()/(q3&pc).sum(),(q3&c&pc).sum()/(q3&c).sum()))
out['purity']=dict(n=int(q.sum()),spec_alone=int((q&sa).sum()),phot_alone=int((q&pa).sum()),both=int((q&sa&pa).sum()))
json.dump(out,open(HERE+'sightlines.json','w'),indent=1,default=float)
