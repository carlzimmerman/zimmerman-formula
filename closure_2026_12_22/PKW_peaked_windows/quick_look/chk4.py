# own check of PKW4: (1) a fog weakens a lone body's extra pull; (2) in-plane ripples of a flat layer near the Sun, second variation by finite differences of my own pull functions
from peak import *
G=4.30091e-6; KP=3.0857e19; A0=9.3603e-11*KP/1e6; Z=np.load("laws.npz")
def fog(M,b,d,m=3):
    law=Law(m,Z[str(m)]); e=.01*d; o=0.
    for rs in np.exp(np.arange(math.log(.03*d),math.log(80*d),.07)):
        s=rs*rs; st=.25*rs; z=np.arange(-7*rs-d,7*rs+d,st); R=(np.arange(28)+.5)*st; n=(2*math.pi*s)**-1.5; r2=z[None]**2+R[:,None]**2; g=M*n*np.exp(-r2/(2*s)); F,Fq=law.fields(g+b,g*(r2/s-3)/s,s,G,A0); w=2*math.pi*R[:,None]*st*st; f=0
        for sg in (1,-1):
            t=(z[None]-d-sg*e)**2+R[:,None]**2; k=n*np.exp(-t/(2*s)); f+=sg*((F*k+Fq*k*(t/s-3)/s)*w).sum()
        o+=-f/(2*e)*2*s*.07
    return o
for M in (1e9,1e10,1e11):
    a=fog(M,0,300.); print("M %.0e at 300 kpc: extra over the law's own %.3f; lost with 6.7 / 43 Msun/kpc^3: %.0f / %.0f per cent"%(M,a/((np.sqrt(.25+A0*300**2/(G*M))-.5)*G*M/300**2),100*(1-fog(M,6.7,300.)/a),100*(1-fog(M,43.,300.)/a)),flush=True)
# ripple: rho = Sig(1+eps cos kx) N(z;h^2). First-order change of the potential-like fields F,Fq from finite differences, folded back
def S(k,Sig,h,a0,m=3):
    law=Law(m,Z[str(m)]); num=0.; new=0.
    for rs in np.exp(np.arange(math.log(.02*min(h,1/k)),math.log(12*max(h,1/k)),.05)):
        s=rs*rs; v=s+h*h; z=np.linspace(0,8*math.sqrt(v),400); dz=z[1]-z[0]; N,N2=nz(z,v); t=math.exp(-s*k*k/2); r=Sig*N; q=Sig*N2; dr=t*Sig*N; dq=t*Sig*(N2-k*k*N); e=2e-3
        Fp,Qp=law.fields(r+e*dr,q+e*dq,s,G,a0); Fm,Qm=law.fields(r-e*dr,q-e*dq,s,G,a0); num+=(((Fp-Fm)*dr+(Qp-Qm)*dq)/(2*e)).sum()*dz*s; new+=(4*math.pi*G*dr*dr).sum()*dz*s
    return num/new
from math import erfc
def need(Sig,h,kap,a0,m,extra=True):
    b=0.
    for k in np.exp(np.linspace(math.log(.3),math.log(120),60)):
        T_=math.exp(min((k*h)**2,600))*erfc(k*h); B=1+(S(k,Sig,h,a0,m) if extra else 0); b=max(b,(2*math.pi*G*Sig*k*T_*B-kap**2)/k**2)
    return math.sqrt(max(b,0))
if __name__=="__main__":
    h,kap=float(sys.argv[1]),float(sys.argv[2]); print("Sun's place: Newton %.1f, m=3 %.1f km/s"%(need(44.3e6,h,kap,A0,3,False),need(44.3e6,h,kap,A0,3)))
