"""Own solver against the stored tables T (dex in g), all galaxies and the six longest-listed per set as examples."""
from r1_field import *
o=[]
for g in load(tuple("ABX")):
    F=np.load(os.path.join(H,"fields",g["nm"]+".npz")); x=g["R"]/g["Rd"]; k=np.isfinite(F["T"]).all((0,1))&g["fin"]; d=(F["T"]-g["T"])[:,:,k]; e=.5*np.log(10)*d[2,2]
    f=lambda m:np.sqrt(np.mean(e[m]**2)) if m.any() else np.nan
    big=(abs(g["T"][2,2][k])<.3); o.append((g["nm"],g["set"],f(big&(x[k]<2)),f(big&(x[k]>=2)),np.median(e),np.sqrt(np.mean((.5*np.log(10)*g["T"][2,2][k][big])**2)),float(F["res"])))
a=np.array([q[2:] for q in o]); print("rms difference in ln V at M/L 0.5, a0 0.9: median galaxy inside %.4f, beyond %.4f; 90 per cent %.4f, %.4f; effect itself (rms) %.3f; worst solver residual %.1e"%(*np.nanmedian(a[:,:2],0),*np.nanpercentile(a[:,:2],90,axis=0),np.nanmedian(a[:,3]),a[:,4].max()))
for q in o:
    if q[0] in ("NGC2403","NGC3198","DDO154","NGC2841","UGC00731","IC2574","F583-1","NGC6503"): print("%-10s %s inside %.4f beyond %.4f median %+.4f effect %.3f"%q[:6])
print("worst five inside:",[(q[0],round(q[2],3)) for q in sorted(o,key=lambda q:-np.nan_to_num(q[2]))[:5]])
