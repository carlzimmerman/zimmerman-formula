"""Plain check with no noise model: how often do measured and forecast w1 share a sign?"""
import numpy as np, sys; from common import *
d=np.load(sys.argv[1]); s=np.load(DATA+"/sources.npz"); w=np.load(DATA+"/measurement/measurement/new_w1.npz")["w1_mf_r"][s["rows"]]; f,sp=d["w1"],d["w1_spread"]
for t in (0,1e-3,3e-3):
    g=(np.abs(f)>t)&(np.abs(f)>1*sp); k=(np.sign(f[g])==np.sign(w[g])).mean(); print("|forecast| > %.0e and > its spread: n %d, same sign %.3f +- %.3f, median w1*sign(f) %.1e, median |f| %.1e"%(t,g.sum(),k,.5/g.sum()**.5,np.median(w[g]*np.sign(f[g])),np.median(np.abs(f[g]))))
