# k03's shape test 1, its own sample, errors and estimator, with the peaked law's boost in place of its hypotheses
import sys,math,numpy as np
import os; R=os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","..","..","hunt_2026"); sys.path.insert(0,R)
import k03_gmc_efe_saturation_law as K
from scipy.interpolate import RegularGridInterpolator as RGI
B=np.load("cloud.npy",allow_pickle=True).item(); d=K.load(); LM=np.array([4.,5.,6.,7.]); LR=np.log10([10.,25.,60.,130.])
base=(np.isfinite(d["Sigma"]*d["sigv"]*d["R"]*d["M"]*d["Rgal"]*d["D"])&(d["M"]>0)&(d["R"]>0)&(d["sigv"]>0)&(d["Rgal"]>.5)&(d["D"]>0)); sg=base&(d["Rang"]>2*K.BEAM_DEG)&(d["Npix"]>=20)&(d["M"]>1e4)&(d["Sigma"]>30)
print("clouds",sg.sum(),"M 5/50/95%%: %s  R: %s"%(np.percentile(d["M"][sg],(5,50,95)).round(-3),np.percentile(d["R"][sg],(5,50,95)).round(0)),"off the grid (held at its edge):",int(((np.log10(d["R"][sg])>LR[-1])|(np.log10(d["R"][sg])<LR[0])|(d["M"][sg]>1e7)).sum()))
S=d["Sigma"][sg]; Rc=d["R"][sg]; rng=np.random.default_rng(20260903); Mt=np.pi*S*Rc**2; x=np.stack([np.clip(np.log10(Mt),4,7),np.clip(np.log10(Rc),LR[0],LR[-1])],1)
def slope(al,a0,n=100):
    o=[]
    for _ in range(n):
        sv=np.sqrt(al*K.G*(math.pi*S*K.Msun/K.pc**2*(Rc*K.pc)**2)/(5*Rc*K.pc))/1e3; Sm=S*10**(.15*rng.standard_normal(len(S))); svm=sv*(1+.05*rng.standard_normal(len(S))); Rm=Rc*(1+.2*rng.standard_normal(len(S))); g=(Rm>0)&(svm>0); M=np.pi*Sm[g]*Rm[g]**2
        o.append(K.fitslope(np.log10(K.G*M*K.Msun/((Rm[g]*K.pc)**2*a0)),np.log10(5*(svm[g]*1e3)**2*Rm[g]*K.pc/(K.G*M*K.Msun)))[0])
    return np.mean(o),np.std(o)
dat=(-.418,.034)
for ft in ("canonical","alt"):
    a0=K.A0[ft]; gt=math.pi*K.G*S*K.Msun/K.pc**2/a0
    H=[("Newton",np.ones(len(S))),("isolated",K.nu(gt))]+[("peaked, layer %s, cut %.1f"%k[1:],10**RGI((LM,LR),np.log10(np.maximum(v,.05)))(x)) for k,v in B.items() if k[0]==ft]
    for n,al in H: m,s=slope(al,a0); print("%-9s %-34s median boost %.2f  slope %+.3f +- %.3f  data %+.3f: %.1f errors"%(ft,n,np.median(al),m,s,dat[0],abs(m-dat[0])/math.hypot(s,dat[1])))
