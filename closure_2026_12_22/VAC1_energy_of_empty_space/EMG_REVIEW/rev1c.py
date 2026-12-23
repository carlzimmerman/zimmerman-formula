from rev_lib import *
S=[s for s in sparc()]; U=.5
ok=[(s['e']/s['V']<.1)&(s['vg2']+U*s['vd2']+1.4*U*s['vb2']>0) for s in S]
r=[s['r'][o] for s,o in zip(S,ok)]; vb=[(s['vg2']+U*s['vd2']+1.4*U*s['vb2'])[o] for s,o in zip(S,ok)]; b=np.concatenate([v/x for v,x in zip(vb,r)])*ACC
ls=np.array([np.log10(1e9*U*(s['L']+.4*s['Lb'])) for s in S])
def a0(rel,sh=0,dc=0,sc=1.,con=0,c='diemer19'):
    lM=np.interp(ls,sgrid,halo_of_star(rel)[0])+sh; lc=np.interp(lM,lm,cmodel(c))+dc
    x=np.concatenate([(v+sc*vh2(q,m,k,v,con))/q for v,q,m,k in zip(vb,r,lM,lc)])*ACC; return fit_a0(b,x)[0]
for rel in('moster13','behroozi13','puebla15_blue'):
    print('%-14s a0 %.2e | halo masses -0.3 dex %.2e, +0.3 dex %.2e (power in halo mass %+.2f) | concentration -0.1 dex %.2e, +0.1 dex %.2e (power %+.2f)'%(rel,a0(rel),a0(rel,-.3),a0(rel,.3),np.log10(a0(rel,.3)/a0(rel,-.3))/.6,a0(rel,dc=-.1),a0(rel,dc=.1),np.log10(a0(rel,dc=.1)/a0(rel,dc=-.1))/.2),flush=True)
print('concentration follows the ripples as sigma8^p, c at 1e12: see rev4')
