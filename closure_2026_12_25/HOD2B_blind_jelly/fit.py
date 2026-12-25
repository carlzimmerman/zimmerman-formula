"""FDS1B, used for HOD2B: fit cold pull = a[(1-s) ROUND + s FLAT] to windows of a run's log. Use: fit.py ref log [t0 t1] ..."""
import sys, numpy as np
KMS=1.022712
def fit(cold,ref):
    R,z,N,F,O=ref.T; P=np.r_[np.full(11,.03),.015,.037,.15]; e=P*(F+N)
    A=np.c_[O/e,(F-O)/e]; b=cold/e; p,*_=np.linalg.lstsq(A,b,rcond=None); C=np.linalg.inv(A.T@A)
    a=p[0]; s=p[1]/a; chi=((A@p-b)**2).sum(); J=np.array([-s/a,1/a]); es=(J@C@J)**.5
    s1=((b-O/e)*((F-O)/e)).sum()/(((F-O)/e)**2).sum()
    return s,a,chi,es,s1
def main():
    ref=np.loadtxt(sys.argv[1]); L=np.array([[float(x) for x in l.split('|')[0].split()] for l in open(sys.argv[2])]); w=[float(x) for x in sys.argv[3:]]
    t=L[:,0]; n=L[:,33]
    for a0,b0 in zip(w[::2],w[1::2]):
        k=(t>a0+1e-6)&(t<=b0+1e-6)
        if not k.any(): continue
        W=n[k]/n[k].sum(); c=W@L[k,1:15]; o=np.average(L[k,15:31],axis=0)
        s,a,chi,es,s1=fit(c,ref); V=np.sqrt(ref[11:,0]*(ref[11:,2]+c[11:]))/KMS
        ss=[fit(x,ref)[0] for x in L[k,1:15]]
        print('%6.2f-%6.2f s %.3f a %.3f (s at a=1 %.3f, chi2 %.1f, rms of s over bins %.3f) V8 %.1f V20 %.1f V50 %.1f | R8: |z|half %.3f sigz %.1f sigR %.1f vR %.1f sigphi %.1f calm %.3f n %.0f | R20: %.3f %.1f %.1f n %.0f | calm %.4f turned %.3f'%((a0,b0,s,a,s1,chi,np.std(ss))+tuple(V)+(o[0],o[2],o[3],o[4],o[5],o[7],o[1],o[8],o[10],o[11],o[9],L[k,31][-1],L[k,32][-1])))
        print('       cold pulls (km/s)^2/kpc: '+' '.join('%.1f'%(x/KMS**2) for x in c))
        print('       flat reference:          '+' '.join('%.1f'%(x/KMS**2) for x in ref[:,3]))
if __name__=='__main__': main()
