import sys,numpy as np
sys.path.insert(0,'../../closure_2026_12_25/HOD1B_blind_floor'); from fit import fit,KMS
def row(n,w=(12.79,13.79)):
    ref=np.loadtxt(n+'.ref');L=np.loadtxt(n+'.log');k=(L[:,0]>w[0]+1e-6)&(L[:,0]<=w[1]+1e-6);W=L[k,33];c=W@L[k,1:15]/W.sum();s,a,x,e,s1=fit(c,ref);h=np.array([fit(q,ref)[0] for q in L[k,1:15]]);V=np.sqrt(ref[11:,0]*(ref[11:,2]+c[11:]))/KMS;f=ref[:,3];return s,a,x,h.std(),V,c,c/f,L[-1]
np.set_printoptions(precision=3,suppress=True,linewidth=250)
for n in 'g1_s20 g1_s60 g05_s20 g05_s60 g1_s20_half g1_s60_half g05_s20_half g05_s60_half g1_s20_seed2 g1_s60_seed2 g05_s20_seed2 g05_s60_seed2 g1_s20_bits2 g1_s20_fine g1_s20_edgefar g1_s20_C0 k_C0 k_high'.split():
    s,a,x,h,V,c,q,l=row(n);print('%-14s s %.3f a %.3f chi %.1f rms %.3f V %.1f %.1f %.1f'%(n,s,a,x,h,*V),'meet %d pass %d'%(l[34],l[-1]),'done' in open(n+'.txt').read());print('   over flat',q)
    if n in('g1_s20','g1_s60','g05_s20','g05_s60'):print('   pulls kpc/Gyr2',c);print('   pulls 1e-11 m/s2',c*3.08568e19/3.15576e16**2*1e11)
for n in('../fds1b/alt_K500','../fds1b/alt_K0'):
    s,a,x,h,V,c,q,l=row(n);print(n,s,a,V,q)
