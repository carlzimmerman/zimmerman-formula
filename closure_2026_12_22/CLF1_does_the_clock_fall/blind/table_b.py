from family import *; import sys,time
Rs=np.array([0,1,2,3,5,8.]); t0=time.time(); h=.2
mode=sys.argv[1]
grids={'base':[dict()],'check':[dict(nR=130,nz=115),dict(nR=110,nz=100,box=1e4)]}[mode]
for kw in grids:
  print('grid',kw or 'base 90x80 box 1000')
  for L in [float(v) for v in sys.argv[2].split(',')]:
    for q in [.3,1,3,10]:
        s=Fam(q,h,L,**kw); Z=s.bend(); b=w1_of(Z); assert np.isfinite(b)
        print('L %.1f q %4.1f b %.5f'%(L,q,b),'it',s.it,'res %.0e c %.4f sym %.0e unif %.0e neg %d'%(s.rn,s.c,s.sym,s.unif,s.neg),end='')
        if mode=='base': print(' Rb8 %.5f Rb14 %.5f'%(w1_of(s.bend(8,13)),w1_of(s.bend(14,24))),'dev',np.round(s.dev(Rs),4),'Z',np.round(Z(Rs),3),end='')
        print(flush=True)
print('time',time.time()-t0)
