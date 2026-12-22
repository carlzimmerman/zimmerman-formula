# own check of PKW5: extra pull of J1 and J2 on ordinary matter for a point galaxy in its halo, own quadrature (axisymmetric grid) and own e(u); only the halo's shells are taken from the lane's library
import sys; import os; B=os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","..",""); sys.path[:0]=[B+"BLW_window_law/BLW6_with_cold",B+"PKW_peaked_windows/PKW5_with_cold"]
import blw6_lib as L6
from peak import *
G=4.30091e-6; KP=3.0857e19; a0=9.3603e-11*KP/1e6; X=np.load("laws.npz")["3"]; b=BSpline(T,X,3); ug=np.exp(np.linspace(math.log(1e-12),math.log(500.),30000)); Lg=np.log(ug); S=b(Lg); S1=b.derivative()(Lg); e=S/np.sqrt(ug); P0=ug**2*e; ph=ug*(2*e+(S1-S/2)/np.sqrt(ug)); j=int(np.argmax(ph)); hi=.2714
MB=float(sys.argv[1]); M2=L6.m200(MB); cs,cm=L6.shells(M2,0.); mb,mc=6.7,5.41*6.7
def run(form,r):
    eps=.02; out=np.zeros(2); pts=np.array([r*(1-eps),r*(1+eps)]); dl=.09
    for rs in np.exp(np.arange(math.log(.0844)+dl/2,math.log(min(20*r,20000.)),dl)):
        s=rs*rs; n=(2*math.pi*s)**-1.5; q=np.arange(max(0,r-7*rs)+.05*rs,r+7*rs,.1*rs); g=n*np.exp(-q*q/(2*s)); bb=MB*g+mb; qb=MB*g*(q*q/s-3)/s; k,qk=shells(q,cs,cm,s); K=np.maximum(-s*qk/3,0) if form=="J2" else k+mc
        c=np.maximum(-s*qb/(3*bb),0); w=c**3; wp=3*c*c; AA=a0/(G*rs); u=bb/AA; pu=np.interp(np.log(u),Lg,ph); pu=np.where(u>500,hi,pu); Pu=np.interp(np.log(u),Lg,P0)
        Pu=np.where(u>500,P0[-1]+hi*(u-500),Pu); t=2*K/np.maximum(AA*w,1e-300); u1=np.interp(t,ph[:j+1],ug[:j+1]); op=(t<ph[j])&(u>u1); Q=np.where(op,Pu-np.interp(np.log(u1),Lg,P0),0.)
        Vb=np.where(op,np.maximum(AA*w*pu-2*K,0),0)-(c/bb)*AA**2*wp*Q; Vq=-(s/(3*bb))*AA**2*wp*Q
        d=np.array([-1.,1.])*eps*r
        for i,p in enumerate(pts):
            a=q*p/s; f1=np.exp(-(q-p)**2/(2*s)); f2=np.exp(-(q+p)**2/(2*s)); K0=n*(f1-f2)/(2*a); KL=n*((((q-p)**2/s-1)*f1-((q+p)**2/s-1)*f2)/(2*a))/s
            out[i]+=-2*math.pi*G*((Vb*K0+Vq*KL)*4*math.pi*q*q).sum()*.1*rs*2*s*dl
    return (out[1]-out[0])/(2*eps*r)
for r in (12.,25.,100.,200.):
    N=G*(MB+float(L6.coldin(M2,np.array([r]),0.)[0]))/r**2; gb=G*MB/r**2; H=max(gb*(.5+math.sqrt(.25+a0/gb)),N); print("%.0e Msun at %3.0f kpc, dex over the hand rule: J1 %+.3f, J2 %+.3f"%(MB,r,math.log10((N+run("J1",r))/H),math.log10((N+run("J2",r))/H)),flush=True)
