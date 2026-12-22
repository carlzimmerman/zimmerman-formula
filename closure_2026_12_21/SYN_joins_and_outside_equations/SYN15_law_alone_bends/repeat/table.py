from fem import *; import time
Rs=[0,1,2,3,5,8]; t0=time.time(); T={}
for name,kw in [('base',dict(nR=90,nz=80,L=1000.)),('fine',dict(nR=140,nz=125,L=1000.)),('L100',dict(nR=75,nz=68,L=100.)),('L10000',dict(nR=110,nz=100,L=10000.))]:
  for h in [.1,.2,.3]:
    for q in [.3,1,3,10,30]:
        l=disc_case(q,h,**kw); Z=l.bend(12,20); T[name,q,h]=w1_of(Z); assert np.isfinite(l.u).all() and np.isfinite(l.push).all()
        if name=='base':
            print('q',q,'h',h,'ampl',round(1/l.raw,4),'push',np.round(pushprof(l,Rs),4),'Z',np.round(Z(np.array(Rs)*1.),4),'B %.5f'%T[name,q,h],'sym %.0e unif %.0e'%(l.sym,l.unif),'Rb8 %.5f Rb14 %.5f'%(w1_of(l.bend(8,13)),w1_of(l.bend(14,24))),flush=True)
        else: print(name,q,h,'B %.5f'%T[name,q,h],'rel %.1e'%(T[name,q,h]/T['base',q,h]-1),flush=True)
print('time',time.time()-t0)
