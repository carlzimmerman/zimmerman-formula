# INFORMATION ONLY, not part of the wanted numbers: radial momentum flux of star motions, force/area -(1/R)d/dR(R Sigma s_R^2 Z'),
# s_z^2 from vertical virial balance <z dphi/dz>, s_R = s_z/ratio
from fem import *
Rb,nk,k=12.,20,3; t=np.r_[[0]*k,np.linspace(0,Rb,nk+1),[Rb]*k]; nb=len(t)-k-1
xg,wg=np.polynomial.legendre.leggauss(6); e=np.linspace(0,Rb,121); R=(e[:-1,None]+(xg+1)/2*np.diff(e)[:,None]).ravel(); w=(np.diff(e)[:,None]*wg/2).ravel()
dB=np.array([BSpline(t,np.eye(nb)[i],k).derivative()(R) for i in range(nb)])
for h in [.1,.2,.3]:
  for q in [.3,3,30]:
    l=disc_case(q,h); Z=l.bend(Rb,nk); m=l.m; g=np.linspace(0,Rb-1e-9,3000)
    s2=np.array([m.colz(l.u,x,lambda z:sech2(z/h)*z) for x in R])*(m_ratio:=h*np.log(2))   # int z f uz = (int f z)/(int f) * weighted mean; <z>=h ln2
    c0=np.linalg.lstsq(BSpline.design_matrix(g,t,k).toarray(),Z(g),rcond=None)[0]; rhs=l.S@c0; out=[]
    for ratio in [1.,.6]:
        P=np.einsum('iq,jq,q->ij',dB,dB,.5*2*PI*R*w*np.exp(-R)/(2*PI)*s2/ratio**2)
        A=l.S-P; ev=np.linalg.eigvalsh(A); c=np.linalg.lstsq(A,rhs,rcond=1e-12)[0]
        f=lambda r:np.tensordot(c,BSpline.design_matrix(np.minimum(np.ravel(r),Rb*(1-1e-12)),t,k).toarray().reshape(np.shape(r)+(nb,)),(0,-1))
        out.append('s_z/s_R=%.1f B %.5f (neg. modes %d)'%(ratio,w1_of(f),(ev<-1e-12).sum()))
    print('q',q,'h',h,'B0 %.5f'%w1_of(Z),*out,flush=True)
