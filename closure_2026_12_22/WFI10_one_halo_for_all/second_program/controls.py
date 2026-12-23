"""checks that print no tangential signal round real lenses"""
from obs import *
from scipy.stats import chi2
OL=np.load('O_lens.npy'); L=sums(OL); OR=np.load('O_rand.npy'); R=sums(OR); Q=np.load('plant_T.npz'); OP=np.load('O_plant.npy')
s,_=binsel('main'); A=np.where(s,B,0)[:,:,None]; pn=(OP[:,0,:,:,1]*A*A*(1+MB)[None,:,None]).sum(1); pd=(OP[:,0,:,:,0]*A*A*(1+MB)[None,:,None]).sum(1)
print('mean beta-weighted n(z) check, beta at z 0.1, 0.2, 0.3:',beta(np.array([.1,.2,.3])).round(3).tolist())
cx=0;nd=0;crt=0
for c in range(3):
    k=(cl==c)&LZ_['lone']; a=Light(L,R,k); P=pn[k].sum(0)/pd[k].sum(0); E=Q['E'][c]
    print('class',CLS[c],'n',k.sum(),'fresh own sky; planted a',round(float(fit(P,E,a.v)),4),'by ring',(P/E)[:7].round(3))
    print('   cross shear / error',(a.X/a.eX).round(2),'errors: jack',a.eX.round(2),'boot',a.eBX.round(2),' chi2 7 rings',round(float((a.X[:7]**2/a.eX[:7]**2).sum()),1)); cx+=(a.X[:7]**2/a.eX[:7]**2).sum(); nd+=7
    print('   source weight round lenses over random',a.boost.round(3))
    J=a.JR; er=np.sqrt((NPAT-1)*((J-J.mean(0))**2).mean(0)); er=np.maximum(er,a.eX/np.sqrt(NR)); print('   random points tangential',a.Rt.round(3),'over error',(a.Rt/er).round(1)); print('   expected error of a',round(float(1/np.sqrt((Q['S'][c][:7]**2/a.v[:7]).sum())),4))
    g=fit(a.X,Q['S'][c],a.v); print('   a from cross shear',round(float(g),3),'+-',round(float(np.sqrt((NPAT-1)*((fit(a.JX,Q['S'][c],a.v)-g)**2).mean())),3))
print('cross shear all classes chi2',round(float(cx),1),'for',nd,'p',chi2.sf(cx,nd).round(3))
