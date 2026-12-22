"""Estimator check: speeds drawn from the model itself with A = 0 or 1 (a0 1.0); does the fit give A back?"""
from d2_core import *
G=load(); rng=np.random.default_rng(5)
for At in (0.,1.):
    out={s:[] for s in ("out","clean","in_lo")}
    for t in range(6):
        for g in G:
            if "V0" not in g: g["V0"],g["e0"]=g["V"].copy(),g["e"].copy()
            g["V"],g["e"]=g["V0"],g["e0"]; C=cov(g,"step"); md=np.clip(rng.normal(0,.1),-.25,.25); mb=rng.normal(0,.1)
            from scipy.interpolate import RegularGridInterpolator as I
            T=I((MLT,A0T),g["T"])([[np.log10(.5)+md,0.]])[0]
            gn=np.maximum((.5*10**md*g["vd"]+.7*10**mb*g["vb"]+g["vg"])/g["R"],3e-2)
            lv=.5*np.log(gn*nu(gn/U)*g["R"])+At*.5*LN10*T
            y=lv+rng.multivariate_normal(np.zeros(len(gn)),C); fr=g["e"]/g["V"]; g["V"]=np.exp(y); g["e"]=fr*g["V"]
        for s in out:
            Ls=[like(g,masks(g)[s]) for g in G if masks(g)[s].any()]; out[s].append(fit(np.sum(Ls,0))[0])
    print("true A",At,{s:"%.2f +- %.2f per try"%(np.mean(v),np.std(v)) for s,v in out.items()},flush=True)
