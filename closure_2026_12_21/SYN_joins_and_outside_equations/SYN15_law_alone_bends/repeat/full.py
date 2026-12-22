# (5) full nonlinear, both signs of z, no parity
from fem import *; import time,sys
q,h=3.,.2; Rs=[0,1,2,3,5,8]
l=disc_case(q,h); Zl=l.bend(12,20); lin=np.array(pushprof(l,Rs)); print('linear',np.round(lin,4))
def full(ge,Zf,L=2e4,nR=90,nz=85):
    e=edges_sinh(1.2*h,L,nz); m=Mesh(edges_sinh(3.,L,nR),np.r_[-e[:0:-1],e])
    ZR=Zf(m.R); rho=disc_rho(h)(m.R,m.z-ZR)
    mu,Le=ge/(1+ge),1/(1+ge); r=np.hypot(m.RR,m.ZZ)
    far=-ge*m.ZZ-q/(mu*np.sqrt((1+Le)*m.RR**2+m.ZZ**2+1e-30))
    ps=phi_sph(q,r,Mdisc); rt=np.sqrt(q)/ge; ps0=np.interp(rt,np.sort(r),np.sort(ps))
    ini=np.minimum(ps-ps0,0)-ge*m.ZZ; u0=np.where(m.outer,far,ini)
    u,it=solve_bg(m,q,rho,u0,tol=1e-10); M=(m.w*rho).sum()
    az=-m.grad(u)[1]; mean=(m.w*rho*az).sum()/M
    p=np.array([-m.colz(u,R,lambda z:sech2((z-Zf(np.array([float(R)]))[0])/h)) for R in Rs])
    return it,M,mean,p
zero=lambda R:0*np.asarray(R,float)
for ge in [.02,.005]:
    for nm,Zf in [('flat',zero),('bent by +Z_lin*ge',lambda R:ge*Zl(R)),('bent by -Z_lin*ge',lambda R:-ge*Zl(R))]:
        t=time.time(); it,M,mean,p=full(ge,Zf)
        print('ge',ge,nm,'it',it,'mass %.6f'%M,'mean/ge %.5f'%(mean/ge),'ring/ge',np.round(p/ge,4),'ring/mean',np.round(p/mean,4),'t %.0f'%(time.time()-t),flush=True)
it,M,mean,p=full(.02,zero,L=2e5,nR=110,nz=105); print('L=2e5 flat',it,mean/.02,np.round(p/mean,4))
