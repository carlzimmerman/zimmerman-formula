from b7_fit import *; import b2_disc as b2
from scipy.special import i0,i1,k0,k1
# Newton's in-plane pull against the thin-disc formula, and the lift stiffness against a direct large-mesh energy
D=b2.Disc(2,1); er,ez=b2.edges(2,300.); R=b2.q2(er)[0]; g=(D.GR@D.p0).reshape(D.shape)[:,0]
for x in(1.,2.,4.,6.): y=x/2; print('R',x,'in-plane pull, ours/thin disc %.4f'%(np.interp(x,R,g)/(.5*x*(i0(y)*k0(y)-i1(y)*k1(y)))))
for c,name in enumerate(A0):
    k=keepmask(c)
    for h in('rigid','live'):
        f,s2,_=(x[k] for x in case(c,name,h)); W,E=d['w'][k],d['e'][k]; q=f*f; o=np.argsort(-q); print(name,h,'strongest 50 discs hold %.2f of sum f^2, 200: %.2f'%(q[o[:50]].sum()/q.sum(),q[o[:200]].sum()/q.sum()),end='; ')
        m=np.ones(len(f),bool); m[o[:50]]=0; p,s=fit(W[m],E[m],f[m],s2[m],strength(f[m])); print('without them A %.3f +- %.3f'%(p[0],s),end='; ')
        p,s=fit(W,E,f,0*s2,strength(f)); print('no draw spread A %.3f +- %.3f'%(p[0],s),flush=True)
