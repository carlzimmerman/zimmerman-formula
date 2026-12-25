"""Second program: how much Gaia's RUWE rises for a given misfit of the straight path. Clean measure: for stars whose path bends by my finder, the part of the misfit the 9-number path takes away (own CCD units) against RUWE^2 minus the usual RUWE^2 of that brightness. No count is printed.
First try (slope on the whole own scatter, s2_sky.py ruwe) was diluted by CCD outliers: 0.03 to 0.52."""
from s2_lib import *
A=load(True); X=design(A); G=A["S_phot_g_mean_mag"]; b=bins(G); S=dict(np.load(os.path.join(OUT,"stars.npz"))); q=np.flatnonzero(S["D"]>LINE); o=finder(X[q],A["w"][q],A["e"][q],A["ok"][q],full=True); Nc=(A["n"]*A["ok"])[q].sum(1); u=o["use"]
x=(A["n"][q]*u*(o["r5"]**2-o["r9"]**2)).sum(1)/(Nc-5)/S["S2med"][q]; core=np.array([np.median(A["S_ruwe"][b==i]) for i in range(10)]); y=A["S_ruwe"][q]**2-core[b[q]]**2; SL=[]
for lo in range(0,10,2):
    k=np.isin(b[q],(lo,lo+1))&(x>.05)&(x<.4); r=y[k]/x[k]; SL+=[float(np.median(r))]*2; print("brightness bins",lo,lo+1,"slope: middle of ratios %.2f, through the origin %.2f, 0.16 to 0.84: %.2f %.2f"%(np.median(r),(x[k]*y[k]).sum()/(x[k]**2).sum(),*np.quantile(r,[.16,.84])))
np.save(os.path.join(OUT,"ruwe_slope.npy"),np.array(SL))
