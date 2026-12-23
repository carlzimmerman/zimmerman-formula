"""checks a to e and forecast; the tangential signal of the pairs is not printed"""
from alpha import *; from scipy.stats import chi2
p,L,f,q=load(); ra=p['ra'][:,0]; N=len(L.G); print('pairs',N,np.bincount(L.G),'sources used in the 11 rings',int((L.D[:,:,:11,0].sum(2)*(ZM>L.Z[:,None]+.2)).sum()))
L.setup(); u=np.ones(N); np.set_printoptions(precision=3,suppress=True,linewidth=160)
for g in range(3):
    B,C,H=L.boost(np.flatnonzero(L.G==g),u)
    for b in range(4):
        if ZM[b]>GZ[g][0]+.2: print(GN[g],'bin',b+1,'C',C[b],'\n             H',H[b])
print('(b) cross shear alpha_x %.3f'%L.alpha(3),'errors jack %.3f boot %.3f'%L.errors(ra,3,300)); y,v=L.profile(3,u); c=(y**2/v)[:,:11]; print('    chi2 %.1f for 33, p %.3f'%(c.sum(),chi2.sf(c.sum(),33)))
print('(f) forecast error of alpha %.3f'%L.forecast())
def planted(k,Qk='Q'):
    d,Q=L.D,L.Q; w=L.w.copy(); out=[]
    L.D=f(q[k]); L.Q=f(q[Qk]).copy(); L.Q[...,2:]=0
    for b in (False,True): L.setup(boost=b); L.w=w; out.append(L.alpha(2))
    L.D,L.Q=d,Q; L.setup(); return out
a=planted('P'); e=planted('E','EQ'); print('(a) planted model: %.4f without the extra-source step, (c) %.4f with it'%tuple(a)); print('(a2) extra shearless sources thrown in: %.4f without the step, %.4f with it; wanted %.4f'%(*e,a[1]))
_,M,_,_=load('M'); M.HL,M.HR=L.HL,L.HR; M.setup(boost=False); j=M.errors(ra,2,300); print('(d) random places instead of the pairs: tangential %.3f cross %.3f, errors jack %.3f boot %.3f'%(M.alpha(2),M.alpha(3),*j))
