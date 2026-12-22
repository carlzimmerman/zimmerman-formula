# where the bind sits: a round, extended body (Plummer) and an exponential disc, extra pull over the round law's, weak field, for each weight; and the general weight c_lam = c + (1-lam)|...|: c_lam = -s/3 (Lap rho/rho - lam |grad rho|^2/rho^2), lam 0 = peaked, 1 = spread
from spread import *
from spread_test_law import Old
G=1.;a0=1.;Z=np.load("laws.npz"); Z2=np.load("laws2.npz"); nu=lambda y:.5+np.sqrt(.25+1/y)
b=np.exp(np.linspace(math.log(.02),math.log(60),70)); bm=np.sqrt(b[1:]*b[:-1])
for M in (.02,3.):
    mm=M*np.diff(b**3/(1+b*b)**1.5); x=np.array([.3,.7,1.3,3.,8.]); y=M*x/(1+x*x)**1.5
    for n,l in (("peaked m=0",Old(0,Z["0"])),("peaked m=3",Old(3,Z["3"])),("spread m=1",Law2(1,Z2["1"])),("spread m=2",Law2(2,Z2["2"])),("spread m=3",Law2(3,Z2["3"]))):
        o=[]
        for r in x: f=phi([("ball",bm,mm)],l,[(r*.97,0.),(r*1.03,0.)],G,a0,.05,500.,dls=.12); g=M*r**3/(1+r*r)**1.5/r**2; o.append((g+(f[1]-f[0])/(.06*r))/(nu(g)*g))
        print("Plummer, M %.2f, r/b .3 .7 1.3 3 8: total over the round law, %-11s"%(M,n),np.round(o,2),flush=True)
