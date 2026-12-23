"""all sums; prints only the sign of e2 found on single galaxies above 11.2 (no pair members)"""
import sys; from alpha import *
s=np.load(O+'src.npz'); p=np.load(O+'pts.npz'); sky=Sky(*[s[k] for k in ('ra','de','e1','e2','w','b','dcs')]); z=p['zm']; n=len(z); ra,de=p['ra'].ravel(),p['de'].ravel()
st=S0(p['bz'])*(ZM>p['bz'][:,None]+.2); A={}
for sg in (1.,-1.):
    a=sky.sums(p['bra'],p['bde'],p['bz'],sg=sg); d=((st**2)[:,:,None]*a[...,1]).sum((0,1)); y=[(st[:,:,None]*a[...,k]) .sum(1) for k in (2,3)]
    w=1/(y[1]**2).sum(0)**.5/d**0; e=np.sqrt((y[1]**2).sum(0))/d
    print('sign %+d, %d massive single galaxies: tangential'%(sg,len(st)),np.round(y[0].sum(0)/d,1),'\n   cross',np.round(y[1].sum(0)/d,1),'\n   error',np.round(e,1)); A[sg]=(y[0].sum(0)/d/e).sum()
sg=max(A,key=A.get); print('sign taken',sg)
o={'D':sky.sums(ra,de,z,sg=sg),'Q':sky.sums(p['rr'],p['rd'],z[p['ro']],p['ro'],n,sg=sg),'M':sky.sums(p['mr'],p['md'],z,sg=sg)}
o['HL']=sky.sums(p['la'],p['ldc'],z[p['lo']],p['lo'],n,sg=sg); o['HR']=sky.sums(p['lr'],p['ld'],z[p['lro']],p['lro'],n,sg=sg)
G2=np.repeat(p['G'],2); lt=np.log10((10**p['m']).sum(1)); T=np.array([tmodel(0,p['S'][p['G']==g],lt[p['G']==g]) for g in range(3)])
o['P']=sky.sums(ra,de,z,T=T[G2],sg=sg)
# extra sources without shear: 15 per cent at 150 kpc, falling as 1/R, to 630 kpc
r=np.random.default_rng(9); dens=4.83*3600; k=kpd(z); mu=2*np.pi*.15*150*630/k**2*dens; m=r.poisson(mu); i=np.repeat(np.arange(n),m); R0=r.uniform(0,630,len(i))/k[i]; f=r.uniform(0,2*np.pi,len(i))
xd=de[i]+R0*np.sin(f); xa=ra[i]+R0*np.cos(f)/np.cos(np.radians((xd+de[i])/2)); j=r.integers(0,len(s['ra']),len(i))
s2=Sky(np.r_[s['ra'],xa],np.r_[s['de'],xd],*[np.r_[s[c],s[c][j]] for c in ('e1','e2','w','b')],np.r_[s['dcs'],np.zeros(len(i))]); o['E']=s2.sums(ra,de,z,T=T[G2],sg=sg)
o['EQ']=s2.sums(p['rr'],p['rd'],z[p['ro']],p['ro'],n,sg=sg)
np.savez(O+'sums.npz',**o); print('sums stored; none of the pairs printed')
