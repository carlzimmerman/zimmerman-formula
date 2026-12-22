"""SHO41: the laws, as pulls in the plane at 60 radii of one galaxy, for given star scale U, gas factor f, colour slope change c and a0. No speed is used.
round: g = nu(gN/a0) gN. action: the adopted action's own disc field. settling: gN + w (action - gN) + (1 - w) round cloud, w = 1/(1 + (t H0/0.02)^2), t = one orbit on the round relation, H0 = 67.4. round cloud: extra mass [nu(s/a0) - 1] M_b(<r), s = G M_b(<r)/r^2.
Twins with the switch on another scale, constants from set A of SPARC: kpc2 (w = 1/(1 + (R/2 kpc)^2)), rd1 (R over one disc length). hollow: round cloud times R^2/(R^2 + (0.5 disc lengths)^2). 0.02, 2, 1 and 0.5 are FITTED on SPARC; kappa = 1/2 stays FITTED."""
import os,sys,pickle
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); ACC=1e6/3.0856775814913673e19; G=4.30091e-6; H0=67.4e-3; XE=np.arange(1,61)/10.; LU=np.log([.32,.5,.8]); LA=np.log(np.array([.6,.9,1.35,2.025])*1e-10); TAU=.02
L0,LALT=np.log(9.3603e-11),np.log(1.1312e-10); nu=lambda y:.5+np.sqrt(.25+1/np.maximum(y,1e-12)); LN=np.log(10)
def pos(x):
    """x, but bending smoothly to stay above zero below 0.3 (one galaxy with a wild colour profile needs it)"""
    return np.where(x>.3,x,.3*np.exp((np.minimum(x,.3)-.3)/.3))
def lag(x,X,lo,hi):
    """weights of the polynomial through all the solved values X, at x (held beyond the last ones + lo, hi)"""
    x=np.clip(x,X[0]+lo,X[-1]+hi); return np.stack([np.prod([(x-X[j])/(X[i]-X[j]) for j in range(len(X)) if j!=i],axis=0) for i in range(len(X))],-1)
class Gal:
    def __init__(s,x,fd=None):
        z=np.load(os.path.join(fd or os.path.join(HERE,"cache","fields"),x["n"].replace("/","_")+".npz")); s.x=x; s.n=x["n"]; s.rd=float(z["rd"]); s.R=XE*s.rd; s.T=z["T"]
        for k in ("gs","gt","gg","ms","mt","mg"): setattr(s,k,z[k])
    def lnT(s,lu,la):
        """ln(action's pull over the round relation), between the solved cases: parabola in ln star scale, cubic in ln a0"""
        return np.tensordot(np.outer(lag(lu,LU,-.3,.3),lag(la,LA,-.15,.15)),s.T,axes=2)
    def pulls(s,laws,lu=LU[1],lf=0.,c=0.,la=L0,tau=TAU):
        """dict law -> pull (km/s)^2/kpc. lu = ln star scale, lf = ln gas factor, c = change of the slope of mass-to-light against colour (positive = more mass at the centre)"""
        U,f,a=np.exp(lu),np.exp(lf),np.exp(la)/ACC; gN=np.maximum(f*s.gg+U*s.gs*pos(1+c*s.gt/s.gs),1e-9); M=f*s.mg+U*s.ms*pos(1+c*s.mt/s.ms); rnd=nu(gN/a)*gN; o={}
        if set(laws)-{"round","cloud","hollow"}: act=rnd*np.exp(s.lnT(lu,la))
        if set(laws)-{"round","action"}: y=G*M/s.R**2; cl=(nu(y/a)-1)*y
        for l in laws:
            if l=="round": o[l]=rnd
            elif l=="action": o[l]=act
            elif l=="cloud": o[l]=gN+cl
            elif l=="hollow": o[l]=gN+cl*s.R**2/(s.R**2+(.5*s.rd)**2)
            else:
                u=2*np.pi*np.sqrt(s.R/rnd)*H0/tau if l=="settling" else s.R/2. if l=="kpc2" else s.R/s.rd if l=="rd1" else None; w=1/(1+u*u); o[l]=gN+w*(act-gN)+(1-w)*cl
        return o
LAWS=("round","action","settling","cloud","hollow","kpc2","rd1")
def load(group=None,**k): return [Gal(x,**k) for x in pickle.load(open(os.path.join(HERE,"cache","sample.pkl"),"rb")) if group in (None,x["group"])]
if __name__=="__main__":
    S=load(); print(len(S),"galaxies. Median of ln(speed / round relation) in per cent, by R/Rd (models only, nominal stars and gas)"); k=[2,4,6,9,14,19,24,29,34,39]; print("R/Rd      "+"".join(f"{v:7.1f}" for v in XE[k]))
    for nm,la in (("canonical",L0),("alt",LALT)):
        P=[s.pulls(LAWS,la=la) for s in S]
        for l in LAWS[1:]: q=np.array([50*np.log(np.maximum(p[l],1e-9)/p["round"]) for p in P]); print(f"{l:10s}"+"".join(f"{v:7.1f}" for v in np.nanmedian(q,0)[k])+f"   {nm}; middle half at 1 and 2.5: {np.nanpercentile(q[:,9],[25,75]).round(1)} {np.nanpercentile(q[:,24],[25,75]).round(1)}")
    y=np.array([(s.gg+.5*s.gs)*ACC/9.36e-11 for s in S]); print("gN/a0     "+"".join(f"{v:7.2f}" for v in np.median(y,0)[k])); r=np.array([s.pulls(["round"])["round"] for s in S]); w=np.array([1/(1+(2*np.pi*np.sqrt(s.R/q)*H0/.02)**2) for s,q in zip(S,r)]); print("w settling"+"".join(f"{v:7.2f}" for v in np.median(w,0)[k])); hs=np.array([np.interp(-.5,-q,s.R/s.rd) for s,q in zip(S,w)]); print("half settled at R/Rd: 10, 50, 90 per cent of galaxies",np.percentile(hs,[10,50,90]).round(2),"; speed at 2.2 lengths",np.percentile(np.sqrt(r[:,21]*np.array([s.R[21] for s in S])),[10,50,90]).round(0)); print("T not finite in",sum(~np.isfinite(s.T).all() for s in S))
