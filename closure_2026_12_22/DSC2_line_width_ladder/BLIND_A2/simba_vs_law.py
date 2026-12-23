# Simba's own galaxies: spread of speed at the disc's ring when chosen by star mass alone, and with hydrogen; spread relative to law forecast
from core import *
s=Simba(); sf=Simba(ssfr=-11.); D=Discs(); r=D.r
b=G*(1.12*10**D.m+1.28*10**D.lg)/r
rng=np.random.default_rng(1)
def one(S,use):
    if use: ix=S.idx(D.m[:,None],D.mh[:,None])[:,0,:]
    else:
        o=np.argsort(S.ms); j=np.searchsorted(S.ms[o],D.m); ix=o[np.clip(j[:,None]+np.arange(-20,20)[None,:],0,len(o)-1)]
    V=0.5*np.log10(b[:,None]+10**S.lvd2(ix,r[:,None])); return V
A=one(s,True);B=one(s,False);C=one(sf,False)
law=0.5*np.log10(0.5*(b+np.sqrt(b*b+4*a0u(9.36e-11)*r*b)))
U=UM(); q=U.med(D.T,r)[:,38]; uV=0.5*np.log10(b+10**q); du=np.stack([U.draw(D.m,r,rng) for _ in range(20)],1); uV2=0.5*np.log10(b[:,None]+10**du)
print('bin  spread(V): by M*,MHI | by M* all | by M* star-forming | UM ; middle minus law (canonical): MHI-matched, M* only, M* SF, UM')
for k,i in enumerate(D.ib):
    f=lambda V: mad((V[i]-np.median(V[i],1)[:,None]).ravel())
    print('%.2f  %.3f %.3f %.3f %.3f   %+.3f %+.3f %+.3f %+.3f'%(D.bc[k],f(A),f(B),f(C),mad((uV2[i]-uV[i][:,None]).ravel()),*[np.median((np.median(V[i],1)-law[i])) for V in (A,B,C)],np.median(uV[i]-law[i])))
