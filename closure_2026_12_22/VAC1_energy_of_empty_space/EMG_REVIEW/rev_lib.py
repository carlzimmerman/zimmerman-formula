"""EMG_REVIEW library. Independent: written before emg*.py were opened."""
import numpy as np, os, glob, re
from colossus.cosmology import cosmology
from colossus.halo import concentration, mass_adv
from colossus.lss import mass_function
R=os.path.abspath(os.path.join(os.path.dirname(__file__),'..','..','..'))
G=4.30091e-6            # kpc km^2/s^2/Msun
ACC=1e6/3.0856776e19    # (km/s)^2/kpc -> m/s^2
cosmo=cosmology.setCosmology('rev',dict(flat=True,H0=67.4,Om0=0.315,Ob0=0.0493,sigma8=0.811,ns=0.965))
h=0.674; FB=0.0493/0.315; RHOC=cosmo.rho_c(0)*h*h   # Msun/kpc^3
CAN,ALT=9.3603e-11,1.1312e-10

def sparc(qmax=2,imin=30,nmin=5):
    out=[]
    L=open(R+'/real_research/data/SPARC_Lelli2016c.mrt').read().split('\n')
    k=[i for i,l in enumerate(L) if l.startswith('-----')][-1]
    for l in L[k+1:]:
        t=l.split()
        if len(t)<18: continue
        n=t[0]; T,D,eD,fD,inc,ei,L36=int(t[1]),float(t[2]),float(t[3]),int(t[4]),float(t[5]),float(t[6]),float(t[7])
        Rd,SB,MHI,Q=float(t[11]),float(t[12]),float(t[13]),int(t[17])
        if Q>qmax or inc<imin: continue
        f=R+'/real_research/data/sparc_data/%s_rotmod.dat'%n
        if not os.path.exists(f): continue
        a=np.loadtxt(f,ndmin=2); a=a[(a[:,1]>0)&(a[:,0]>0)]
        if len(a)<nmin: continue
        # bulge light: enclosed V^2 r/G of the bulge at Upsilon=1 (sphere)
        Lb=float(np.max(a[:,5]**2*a[:,0]/G))/1e9 if a[:,5].max()>0 else 0.
        out.append(dict(n=n,T=T,D=D,eD=eD,fD=fD,i=inc,ei=max(ei,1.),L=L36,Lb=min(Lb,L36),Rd=Rd,SB=SB,MHI=MHI,Q=Q,
          r=a[:,0],V=a[:,1],e=a[:,2],vg2=a[:,3]*abs(a[:,3]),vd2=a[:,4]**2,vb2=a[:,5]**2))
    return out

# ---------- star mass to halo mass --------------------------------------------------
lm=np.linspace(9.5,15.,1101)                # log M (own definition)
def b13(x,al,de,ga):
    return -np.log10(10**(-al*x)+1)+de*np.log10(1+np.exp(x))**ga/(1+np.exp(np.minimum(10**(-x),700.)))
def bform(e,m1,al,de,ga): return e+m1+b13(lm-m1,al,de,ga)-b13(0.,al,de,ga)
def dpl(N,m1,b,g): return np.log10(2*N)+lm-np.log10(10**(-b*(lm-m1))+10**(g*(lm-m1)))
def um(e,m1,a,b,d,lg):
    x=lm-m1; return m1+e-np.log10(10**(-a*x)+10**(-b*x))+10**lg*np.exp(-.5*(x/d)**2)
fblue=1/(1+np.exp(-(1.90-2.53*(lm-11.))))     # Rodriguez-Puebla: 0.87 at 1e11, 0.20 at 2e12
REL={  # log M*(M), definition, scatter of log M* at fixed M, weight of late types
 'moster13':(dpl(0.0351,11.590,1.376,0.608),'200c',0.15,1),
 'behroozi13':(bform(-1.777,11.514,1.412,3.508,0.316),'vir',0.218,1),
 'behroozi19':(um(-1.435,12.081,1.957,0.474,0.386,-1.065),'vir',0.20,1),
 'behroozi19_sf':(um(-1.426,12.071,1.985,0.448,0.407,-1.149),'vir',0.20,fblue),
 'kravtsov18':(bform(-1.642,11.35,1.779,4.394,0.547),'200c',0.20,1),
 'girelli20':(dpl(0.0494,11.81,0.94,0.726),'200c',0.20,1),
 'puebla15_blue':(bform(-1.593,11.581,1.500,4.293,0.396),'vir',0.118,fblue)}
_conv={}
def to200c(d):
    if d=='200c': return lm
    if d not in _conv:
        M=10**lm*h; m,_,_=mass_adv.changeMassDefinitionCModel(M,0.,d,'200c',profile='nfw',c_model='diemer19'); _conv[d]=np.log10(m/h)
    return _conv[d]
_dn={}
def dn(d):
    if d not in _dn: _dn[d]=mass_function.massFunction(10**lm*h,0.,mdef=d,model='tinker08',q_out='dndlnM')
    return _dn[d]
sgrid=np.linspace(6.0,12.6,331)
def halo_of_star(rel,how='count'):
    """returns mean log M200c and spread on sgrid"""
    if rel=='mandelbaum16_blue':
        s=np.array([10.29,10.63,10.94,11.18,11.35]); m=np.array([11.80,11.73,12.15,12.61,12.69])-np.log10(.673)
        w=1/np.array([.18,.15,.09,.105,.22])**2; p=np.polyfit(s-10.9,m,1,w=np.sqrt(w))
        x=np.polyval(p,sgrid-10.9)-0.5*np.log(10)*0.2**2      # mean mass -> median, spread 0.2 dex
        a,_=halo_of_star('puebla15_blue','count')
        M=10**np.clip(x,10,15)*h; mm,_,_=mass_adv.changeMassDefinitionCModel(M,0.,'200m','200c',profile='nfw',c_model='diemer19')
        x=np.log10(mm/h); j=np.argmin(abs(sgrid-10.3)); 
        return np.where(sgrid<10.3,a+x[j]-a[j],x),np.full(len(sgrid),.2)
    s,d,sc,w=REL[rel]; m2=to200c(d)
    if how=='mean':
        ss=np.maximum.accumulate(s)+1e-9*np.arange(len(s)); x=np.interp(sgrid,ss,m2); sl=np.gradient(np.interp(sgrid,ss,m2),sgrid)
        return x,sc*sl
    P=np.exp(-.5*((sgrid[:,None]-s[None])/sc)**2)*dn(d)*w
    P/=P.sum(1)[:,None]; mu=(P*m2).sum(1); return mu,np.sqrt((P*(m2-mu[:,None])**2).sum(1))
def cmodel(name):
    M=10**lm*h; c,_=concentration.modelDutton(M) if False else (concentration.concentration(M,'200c',0.,model=name),0)
    return np.log10(c)
CSC={'dutton14':0.11,'diemer19':0.16,'ishiyama21':0.14}
def mnfw(x): return np.log(1+x)-x/(1+x)
def vh2(r,lM,lc,vbar2=None,contract=False):
    """V^2 of the cold part. M200c total; cold share 1-FB."""
    M=10**lM; c=10**lc; rv=(3*M/(4*np.pi*200*RHOC))**(1/3.); Md=(1-FB)*M*mnfw(r*c/rv)/mnfw(c)
    if contract:
        eta=np.maximum(vbar2,0)*r/G/(Md*FB/(1-FB)); Md=Md*(0.45+0.38*(eta+1.16)**0.53)
    return G*Md/r
def formB(b,a0): return .5*(b+np.sqrt(b*b+4*a0*b))
def fit_a0(b,g,w=None):
    """least squares in log g"""
    w=np.ones(len(b)) if w is None else w
    A=np.linspace(-11.2,-9.2,401); c=[(w*(np.log10(g)-np.log10(formB(b,10**a)))**2).sum() for a in A]
    j=int(np.clip(np.argmin(c),1,399)); p=np.polyfit(A[j-1:j+2],c[j-1:j+2],2); a=-p[1]/2/p[0]
    return 10**a, np.sqrt(np.polyval(p,a)/w.sum())
