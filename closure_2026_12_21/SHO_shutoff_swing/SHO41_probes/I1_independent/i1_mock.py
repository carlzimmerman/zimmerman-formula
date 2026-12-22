"""I1 test on simulated speeds: known size, all other numbers drawn at random, noise from the practice group. python3 -I i1_mock.py dir seed0 n"""
import sys; sys.path.insert(0,sys.argv[1])
import i1_fit as F; from i1_fit import *
np.set_printoptions(precision=3,suppress=True,linewidth=170)
h=np.log([.015,.062,.067,.617,1.16]); s=Sam('locked'); W=s.W; mdl=s.vr.copy(); f0=s.f0
for sd in range(int(sys.argv[2]),int(sys.argv[2])+int(sys.argv[3])):
    for truth,law,z in (('round','A',0.),('action','A',1.),('settling','B',1.)):
        r=np.random.default_rng(1000*sd+7); p=P0.copy(); p[0]=np.log(1.1)+.1*r.normal()
        for k in range(1,6): p[k]+=SP[k]*r.normal()
        p[2]=P0[2]+.1*r.normal(); p[7]=z; s.law=law
        V=np.zeros((s.ng,61)); ng=s.ng
        a,b,c=[np.clip(r.normal(size=ng),-2.5,2.5) for _ in range(3)]
        # full non-linear draw, galaxy by galaxy, on a small grid of quantiles (8 groups)
        q=r.integers(0,40,ng)
        for t in range(40):
            i=np.where(q==t)[0]
            if len(i)==0: continue
            aa,bb,cc=a[i[0]],b[i[0]],c[i[0]]; V[i]=s.nodes(p,dls=aa*.1*L10,dlg=bb*s.sH[i[0]],dct=cc*.2)[i]
        V*=np.exp(np.hypot(np.radians(4)/np.tan(np.radians(s.inc)),.5*s.sD)*r.normal(size=ng))[:,None]
        m=np.einsum('gbn,gn->gb',W,V); vr=np.where(s.m,np.maximum(m,10),1); old=(s.vr,s.vtop); s.set_ref(vr)
        L=np.linalg.cholesky(s.cov_noise(h)); t=np.sqrt(6/r.chisquare(6,ng)); no=(L@r.normal(size=m.shape)[:,:,None])[:,:,0]*t[:,None]
        y=m+no*s.vr+s.sd*(5*r.normal(size=ng))[:,None]; s.y=y*s.m
        s.set_ref(old[0]/s.f0[:,None]*np.array([np.median(s.y[i][s.m[i]]/(old[0][i]/s.f0[i])[s.m[i]]) for i in range(ng)])[:,None])
        o=[]
        for l in 'AB': s.law=l; pp,f,e,_=s.fit(h); o+=[pp[7],e[7]]
        print(truth,sd,'A %.3f %.3f B %.3f %.3f'%tuple(o),flush=True); s.vr,s.vtop=old
