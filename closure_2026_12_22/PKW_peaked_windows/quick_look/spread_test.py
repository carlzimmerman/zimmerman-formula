import sys
from spread import *
G=4.30091e-6; KP=3.0857e19; A0=[9.3603e-11*KP/1e6,1.1312e-10*KP/1e6]; Z=np.load("laws.npz"); Z2=np.load("laws2.npz"); nu=lambda y:.5+np.sqrt(.25+1/y)
class Old(Law):
    def fields(s,rho,q,p,ss,G,a0): a,b=Law.fields(s,rho,q,ss,G,a0); return a,b,0*a
LAWS=[("old c, m=0",Old(0,Z["0"])),("old c, m=3",Old(3,Z["3"]))]+[("spread, m=%d"%m,Law2(m,Z2[str(m)])) for m in (0,1,2,3,4)]
def lump():
    b=[("gauss",1e10,.02**2,.02**2)]
    for n,l in LAWS:
        o=[]
        for r in (2.,20.): f=phi(b,l,[(r*.98,0.),(r*1.02,0.)],G,A0[0],.03*r,3e2*r); gN=G*1e10/r**2; o.append((gN+(f[1]-f[0])/(.04*r))/(nu(gN/A0[0])*gN))
        print("lump, total over the law at 2, 20 kpc: %-14s"%n,np.round(o,4),flush=True)
def sun():
    def expd(M,Rd,n=160): e=np.exp(np.linspace(math.log(.01*Rd),math.log(12*Rd),n)); return np.sqrt(e[1:]*e[:-1]),np.diff(M*(1-(1+e/Rd)*np.exp(-e/Rd)))
    Rd=2.6; M=44.3e6*2*math.pi*Rd**2*math.exp(8.2/Rd); b=np.exp(np.linspace(math.log(.05),math.log(6),40)); C=[("disc",*expd(M,Rd),.3),("ball",np.sqrt(b[1:]*b[:-1]),1e10*np.diff((b/(b+.6))**2*(6.6/6)**2))]
    for n,l in LAWS:
        o=[]
        for a in A0: f=phi(C,l,[(8.2,1.08),(8.2,1.12)],G,a,.0866,600.,dls=.1); o.append((f[1]-f[0])/.04/(2*math.pi*G)/1e6)
        print("Sun, extra K_z/2piG at 1.1 kpc (about 14 wanted): %-14s canonical %.1f, alt %.1f"%(n,*o),flush=True)
def shape():
    r=1e4; K0=None
    for n,l in LAWS:
        o=[]
        for vR,vz in (((.12*r)**2,(.04*r)**2),((.12*r)**2,(.12*r)**2)): f=phi([("gauss",1.,vR,vz)],l,[(.001*r,r),(r,0.)],1.,1.,.03*r,3e2*r); o.append(f[1]-f[0])
        d=o[0]-o[1]; K0=K0 or d; print("far halo, K (5.33 m=0, 2.06 old m=3 on record; present field 3 to 4.5): %-14s %.2f   round-source check %.1e"%(n,5.33*d/K0,o[1]/d),flush=True)
{"lump":lump,"sun":sun,"shape":shape}[sys.argv[1]]()
