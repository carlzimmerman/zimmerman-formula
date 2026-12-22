# does a neighbour change the inside of a galaxy? Two lumps, own 3-D-free check: the pull of lump A on a star at d from A, with lump B at distance X behind it, minus the mean of the two sides (tide removed)
from peak import *
G=4.30091e-6; KP=3.0857e19; A0=9.3603e-11*KP/1e6; Z=np.load("laws.npz"); nu=lambda y:.5+np.sqrt(.25+1/y)
# axis symmetric about the line A-B: rho_s is the sum of two Gaussians. Pull along the axis at z=d and z=-d from A (A at 0, B at X)
def run(m,MA,MB,X,d):
    law=Law(m,Z[str(m)]); res=np.zeros(2); e=.01*d
    for rs in np.exp(np.arange(math.log(.03*d),math.log(60*X),.07)):
        s=rs*rs; st=.25*rs; lo,hi=-7*rs-d,7*rs+d; z=np.arange(lo,hi,st); R=(np.arange(28)+.5)*st; n=(2*math.pi*s)**-1.5
        gA=n*np.exp(-(z[None]**2+R[:,None]**2)/(2*s)); gB=n*np.exp(-((z[None]-X)**2+R[:,None]**2)/(2*s)); rho=MA*gA+MB*gB; q=MA*gA*((z[None]**2+R[:,None]**2)/s-3)/s+MB*gB*(((z[None]-X)**2+R[:,None]**2)/s-3)/s
        F,Fq=law.fields(rho,q,s,G,A0); w=2*math.pi*R[:,None]*st*st
        for i,p in enumerate((d,-d)):
            f=0
            for sg in (1,-1):
                r2=(z[None]-p-sg*e)**2+R[:,None]**2; k=n*np.exp(-r2/(2*s)); f+=sg*((F*k+Fq*k*(r2/s-3)/s)*w).sum()
            res[i]+=-f/(2*e)*2*s*.07                       # +dPhi/dz
    return .5*(res[0]-res[1]),.5*(res[0]+res[1])           # inward pull (mean of both sides), common push toward B is -second
for m in (0,2,3):
    MA=5e10; d=20.; gN=G*MA/d**2; o=[]
    for X in (1e5,1000.,300.,100.,60.):
        a,b=run(m,MA,5e10,X,d); o.append((int(X),round((gN+a)/(nu(gN/A0)*gN),4),"%.3f"%(-b/(G*5e10/X**2)+1)))
    print("m=%d: neighbour at X kpc, pull inside over the lone law, push toward the neighbour over Newton's:"%m,o)
