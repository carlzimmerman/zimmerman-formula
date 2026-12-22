from peak import *
from scipy.special import iv,kv
G=4.30091e-6; KP=3.0857e19; A0=[9.3603e-11*KP/1e6,1.1312e-10*KP/1e6]; Z=np.load("laws.npz"); ms=[0,2,3,4]; L=[Law(m,Z[str(m)]) for m in ms]; nu=lambda y:.5+np.sqrt(.25+1/y)
def expd(M,Rd,n=260): e=np.exp(np.linspace(math.log(.01*Rd),math.log(12*Rd),n)); return np.sqrt(e[1:]*e[:-1]),np.diff(M*(1-(1+e/Rd)*np.exp(-e/Rd)))
# control: a compact lump
r=np.array([1.,5.,20.]); gN=G*1e10/r**2; o=pulls([("ball",np.array([.02]),np.array([1.]))],[[1e10]],L,r,0.,G,A0,.02,3e3); print("lump, total/law:",np.round((gN+o[:,0,0])/(nu(gN/A0[0])*gN),4).tolist())
# Milky Way-like disc: 44.3 Msun/pc2 at 8.2 kpc
Rd=2.6; M=44.3e6*2*math.pi*Rd**2*math.exp(8.2/Rd); rr,mm=expd(M,Rd); b=np.exp(np.linspace(math.log(.05),math.log(6),50)); bm=np.sqrt(b[1:]*b[:-1]); bb=1e10*np.diff((b/(b+.6))**2*(6.6/6)**2)
o=pulls([("disc",rr,mm,.3),("ball",bm,bb)],[[1,1]],L,np.array([8.2]),1.1,G,A0,.05,3e3); print("Sun, extra K_z/2piG at 1.1 kpc, m=0,2,3,4 (canonical / alt):",np.round(o[:,0,:,0]/(2*math.pi*G)/1e6,1).tolist())
print("   ratio to plain:",np.round(o[:,0,0,0]/o[0,0,0,0],2).tolist())
for M,Rd,n in ((3e8,2.,"faint"),(1e10,3.,"middling"),(5e10,3.,"bright")):
    rr,mm=expd(M,Rd); x=np.array([.5,1,2,4,8]); r0=x*Rd; y=x/2; gN=2*G*M/Rd*y*y*(iv(0,y)*kv(0,y)-iv(1,y)*kv(1,y))/r0
    o=pulls([("disc",rr,mm,.1*Rd)],[[1]],L,r0,0.,G,A0,.03*Rd,3e3*Rd); print(n,"r/Rd",x.tolist(),"y",np.round(gN/A0[0],3).tolist())
    for i,m in enumerate(ms): print("   m=%d log10(pull/law):"%m,np.round(np.log10((gN+o[i,0,0])/(nu(gN/A0[0])*gN)),3).tolist())
