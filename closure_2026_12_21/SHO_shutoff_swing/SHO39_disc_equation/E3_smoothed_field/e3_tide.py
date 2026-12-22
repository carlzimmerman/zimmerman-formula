"""third round: a smooth length without an absolute potential that is blind to the disc's own thin layer: l^2 = 1.5 c^2 g^2 A/B, A = sum of squared tide eigenvalues, B = sum over pairs of their squared products.
Point mass l = c r; uniform ball l = 1.22 c r; thin layer: g over the in-plane tide. python e3_tide.py"""
import e3_core as E, e3_more as M, numpy as np; S=E.S
def tide2(c,g,P,a0,ge=0.):
    D,G,gg,t,w,tt=E.size(g,P); g2=gg**2+ge**2; T=np.zeros((len(P),3,3)); T[:,0,0],T[:,1,1],T[:,2,2]=t[:3]; T[:,0,1]=T[:,1,0]=t[3]; T2=T@T; T3=T2@T; A=np.trace(T2,axis1=1,axis2=2); B=(A*A-np.trace(T2@T2,axis1=1,axis2=2))/2
    L=1.5*c*c*g2*A/B; dA,dB=lambda i,j:2*T[:,i,j],lambda i,j:2*A*T[:,i,j]-2*T3[:,i,j]; co=[(1 if i==j else 2)*(dA(i,j)/A-dB(i,j)/B) for i,j in ((0,0),(1,1),(2,2),(0,1))]
    return L,lambda v:sum(D[k].T@(2*v*L*u/g2) for k,u in zip(("gr","gt"),G))+sum(D[k].T@(v*L*u) for k,u in zip(("rr","tt","pp","rt"),co))
if __name__=="__main__":
    import s39_ideal as I; A0=I.A0; Rd=3.; g,m=I.disc("exp",Rd,.3,.3*A0*Rd**2/S.G); P=g.newton(m).ravel(); d=P*.3*np.sin(3*np.log(np.repeat(g.rc,g.nt)))*np.cos(np.tile(g.tc,g.nr))**2; v=E.vol(g)*np.exp(-np.repeat(g.rc,g.nt)/5); h_=1e-5
    print("gradient check",(v@(tide2(.5,g,P+h_*d,A0)[0]-tide2(.5,g,P-h_*d,A0)[0]))/2/h_/(tide2(.5,g,P,A0)[1](v)@d)-1)
    l=np.sqrt(tide2(1.,g,P,A0)[0]).reshape(g.nr,g.nt); i=[np.argmin(abs(g.rc-q*Rd)) for q in I.RR]; print("l/(c R) in the plane",np.round(l[i,-1]/g.rc[i],2),"\nl/(c r) on the axis",np.round(l[i,0]/g.rc[i],2)); print(" "*30+" ".join(f"{q:6.2f}" for q in I.RR))
    for nt,nr in ((64,200),(96,300)):
      for y in (.03,.3,3.):
        g=S.Grid(.01*Rd,400*Rd,nr,nt); M_=y*A0*Rd**2/S.G; hz=.1*Rd; m=g.mass(lambda R,z:M_/(4*np.pi*Rd**2*hz)*np.exp(-R/Rd-z/hz)); R=I.RR*Rd; N=g.gplane(g.newton(m),R); rd=S.nu_s(N/A0)*N; print("GM/Rd2a0",y,"grid",nr,nt)
        for c in (.1,.2,.3,.45):
            print(f"tide2 c={c} matched".ljust(30)+" ".join(f"{q:+.3f}" for q in .5*np.log(g.gplane(M.local(tide2,c)(g,m,A0),R)/rd)),flush=True)
