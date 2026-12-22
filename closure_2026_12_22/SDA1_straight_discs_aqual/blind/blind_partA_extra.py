"""Blind repeat, part A: (i) where the lowest frequencies pile up (local ring frequency at the edge); (ii) one effective frequency for Z(3)-Z(0);
(iii) growth ratios to more figures, and the same for Z(5)-Z(0), Z(1)-Z(0)."""
from blind_partA import *
for q in (0.3,1.4,7.5):
    l=fem.disc_case(q,.1,90,80)
    for Rb,nk in ((8,16),(10,16),(14,28)):
        S,M,P,one=system(l,Rb,nk); a=analyse(S,M,P,one,Rb,nk); print("q %g Rb %g: lowest om2 %.5f; sqrt(q)/Rb^2 %.5f"%(q,Rb,a['om2'][0],q**.5/Rb**2),flush=True)
    r=a['growth']; Ts=np.array([.1,.25,.5,1,2]); it=1/((Ts*GYR)**2*a['s0']); print("   growth",np.round(r,4),"effective om2",np.round(it*r/(1-r),3),"period Gyr %.3f"%(2*np.pi/np.sqrt((it*r/(1-r))[-1])/np.sqrt(a['s0'])/GYR))
    for R in (1.,5.):
        d=basis([R],Rb,nk)[:,0]@a['V']-basis([0.],Rb,nk)[:,0]@a['V']; print("   Z(%g)-Z(0) growth"%R,np.round([(d*a['c']/(a['w']+x)).sum()/(d*a['c']/a['w']).sum() for x in it],4))
    print("   time unit sqrt(R_d/a0) = %.2f Myr"%(1/np.sqrt(a['s0'])/GYR*1e3))
