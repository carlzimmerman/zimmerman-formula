import numpy as np
rng=np.random.default_rng(3); i=np.rad2deg(np.arccos(rng.random(2000000)))
for sg in (3,5,8,10,12):
    o=i+rng.normal(0,sg,len(i)); m=(o>=40)&(o<=80); d=np.log10(np.sin(np.deg2rad(i[m]))/np.sin(np.deg2rad(o[m]))); print("tilt error %2d deg: mean shift in log V %+.4f median %+.4f sd %.3f, below -0.2: %.4f"%(sg,d.mean(),np.median(d),d.std(),(d<-.2).mean()))
