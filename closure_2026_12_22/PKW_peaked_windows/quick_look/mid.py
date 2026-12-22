"""General weight c = -(s/3)[Lap rho/rho - lam |grad rho|^2/rho^2]: lam 0 peaked, 1 spread, 1/2 = -(2s/3) Lap(sqrt rho)/sqrt rho. e(u) solved for one point."""
from spread import *
def solve3(m,lam):
    y=np.exp(np.linspace(math.log(1e-6),math.log(3e4),120)); D=y**-.5; ex=(np.sqrt(.25+1/y)-.5)*y
    ls=np.linspace(math.log(1e-9),math.log(1e11),440); s=np.exp(ls); dl=ls[1]-ls[0]; q=np.linspace(0,7,121)[1:]; dq=q[1]-q[0]
    rho=(2*math.pi*s)[:,None]**-1.5*np.exp(-q*q/2)[None,:]; L=np.log(rho*np.sqrt(s)[:,None]); ok=L>KN[0]; lap=(q*q-3)[None,:]; gr=(-q)[None,:]; c=np.minimum(-(lap-lam*gr**2)/3,1.); w,wp=W(c*np.ones_like(rho),m)
    A=np.zeros((len(D),NB)); P=D[:,None,None]/np.sqrt(s)[None,:,None]; a=q*P; e1=np.exp(-(q-P)**2/2); e2=np.exp(-(q+P)**2/2); A0=(e1-e2)/(2*a); d0=((q-P)*e1+(q+P)*e2)/(2*a)-A0/P; n2=((q-P)**2-1)*e1-((q+P)**2-1)*e2; d2=((q-P)*((q-P)**2-3)*e1+(q+P)*((q+P)**2-3)*e2)/(2*a)-n2/(2*a)/P; h=1e-4
    def b1(PP): aa=q*PP; f1=np.exp(-(q-PP)**2/2); f2=np.exp(-(q+PP)**2/2); return (-(q-PP)*f1+(q+PP)*f2)/(2*aa)-(f1-f2)/(2*aa)/q
    dB=(b1(P*(1+h))-b1(P*(1-h)))/(2*h*P); pre=-(((2*math.pi)**-1.5*4*math.pi*q*q*dq)*(1/np.sqrt(s))[:,None]*(s*dl)[:,None]); E=np.exp(-L/2)*ok
    for j in range(NB):
        B=BSpline.basis_element(T[j:j+5],extrapolate=False); S=np.nan_to_num(B(L))
        if not np.any(S): continue
        S1=np.nan_to_num(B.derivative()(L)); e=E*S; ue=E*(S1-S/2); Fr=2*math.pi*rho*((2*e+ue)*w+e*wp*(lap-2*lam*gr**2)/3); Fq=-2*math.pi*rho*e*wp/3; Fg=2*math.pi*rho*e*wp*2*lam*gr/3; A[:,j]=(pre*(d0*Fr+d2*Fq+dB*Fg)).sum((1,2))
    tot=y+ex; R=np.diff(np.eye(NB),3,axis=0)*3e-4; X=np.linalg.lstsq(np.vstack([A/tot[:,None],R]),np.concatenate([ex/tot,np.zeros(len(R))]),rcond=None)[0]; b=BSpline(T,X,3)
    print("m %d lam %.2f: one point within %.1e; e at 1e-6..100"%(m,lam,(np.abs(A@X-ex)/tot).max()),["%.4g"%(float(b(math.log(x)))/math.sqrt(x)) for x in (1e-6,1e-4,1e-2,1.,100.)],flush=True); return X
class Law3(Law):
    def __init__(s,m,lam,X): Law.__init__(s,m,X); s.lam=lam
    def fields(s,rho,q,p,ss,G,a0):
        r=np.maximum(rho,1e-300); L=np.log(np.maximum(G*r*math.sqrt(ss)/a0,1e-300)); i=np.clip((L-s.g0)/s.dg,0,len(s.S)-1.001); j=i.astype(int); f=i-j; S=(1-f)*s.S[j]+f*s.S[j+1]; S1=(1-f)*s.S1[j]+f*s.S1[j+1]; g=L>s.g0+1e-6; E=np.where(g,np.exp(-np.maximum(L,s.g0)/2),0.); e=E*S; ue=E*(S1-S/2)
        R1=np.where(g,r,1.); a=ss*np.where(g,q,0.)/R1; b=ss*(np.where(g,p,0.)/R1)/R1; c=np.clip(-(a-s.lam*b)/3,-50.,1.); w,wp=W(c,s.m); k=2*math.pi*G*r
        return k*((2*e+ue)*w+e*wp*(a-2*s.lam*b)/3),-k*(ss/3)*e*wp,2*s.lam*(2*math.pi*G)*(ss/3)*e*wp
if __name__=="__main__":
    m,lam=int(sys.argv[1]),float(sys.argv[2]); X=solve3(m,lam); np.save(f"mid_{m}_{lam}.npy",X); l=Law3(m,lam,X); G=4.30091e-6; KP=3.0857e19; A0=[9.3603e-11*KP/1e6,1.1312e-10*KP/1e6]; nu=lambda y:.5+np.sqrt(.25+1/y); tag="m %d lam %.2f"%(m,lam)
    r=1e4; o=[]
    for vR,vz in (((.12*r)**2,(.04*r)**2),((.12*r)**2,(.12*r)**2)): f=phi([("gauss",1.,vR,vz)],l,[(.001*r,r),(r,0.)],1.,1.,.03*r,3e2*r); o.append(f[1]-f[0])
    ref=phi([("gauss",1.,(.12*r)**2,(.04*r)**2)],Law3(0,0.,np.load("laws.npz")["0"]),[(.001*r,r),(r,0.)],1.,1.,.03*r,3e2*r); r0=phi([("gauss",1.,(.12*r)**2,(.12*r)**2)],Law3(0,0.,np.load("laws.npz")["0"]),[(.001*r,r),(r,0.)],1.,1.,.03*r,3e2*r); print(tag,"far halo K = %.2f (m=0 5.33)"%(5.33*(o[0]-o[1])/((ref[1]-ref[0])-(r0[1]-r0[0]))),flush=True)
    def expd(M,Rd,n=160): e=np.exp(np.linspace(math.log(.01*Rd),math.log(12*Rd),n)); return np.sqrt(e[1:]*e[:-1]),np.diff(M*(1-(1+e/Rd)*np.exp(-e/Rd)))
    Rd=2.6; M=44.3e6*2*math.pi*Rd**2*math.exp(8.2/Rd); b=np.exp(np.linspace(math.log(.05),math.log(6),40)); C=[("disc",*expd(M,Rd),.3),("ball",np.sqrt(b[1:]*b[:-1]),1e10*np.diff((b/(b+.6))**2*(6.6/6)**2))]; o=[]
    for a in A0: f=phi(C,l,[(8.2,1.08),(8.2,1.12)],G,a,.0866,600.,dls=.1); o.append((f[1]-f[0])/.04/(2*math.pi*G)/1e6)
    print(tag,"Sun extra (about 14 wanted): %.1f / %.1f"%tuple(o),flush=True); b=np.exp(np.linspace(math.log(.02),math.log(60),70)); bm=np.sqrt(b[1:]*b[:-1])
    for M in (.02,3.):
        o=[]
        for x in (.3,.7,1.3,3.,8.): f=phi([("ball",bm,M*np.diff(b**3/(1+b*b)**1.5))],l,[(x*.97,0.),(x*1.03,0.)],1.,1.,.05,500.,dls=.12); g=M*x/(1+x*x)**1.5; o.append((g+(f[1]-f[0])/(.06*x))/(nu(g)*g))
        print(tag,"Plummer M %.2f, total over the round law:"%M,np.round(o,2),flush=True)
