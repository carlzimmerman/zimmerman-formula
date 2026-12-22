from common import *
L=np.load(WORK+"sky_L.npz"); T=np.load(WORK+"sky_T.npz"); a,b=L['T'],T['T']; ps=np.abs((b[:,1]-a[:,1]+180)%360-180); ok=np.isfinite(ps)
print("central",L['t'],T['t'],"psi",abs((T['t'][1]-L['t'][1]+180)%360-180)); print("r_L",np.nanpercentile(a[:,0],[16,50,84]),"sd",np.nanstd(a[:,0])); print("r_T",np.nanpercentile(b[:,0],[16,50,84]),"sd",np.nanstd(b[:,0]))
print("psi percentiles 2.5,16,50,84,97.5",np.round(np.nanpercentile(ps,[2.5,16,50,84,97.5]),1),"sd %.2f"%np.nanstd(ps),"no top in",int((~ok).sum()),"of",len(ps)); print("corr r_T,psi %.2f"%np.corrcoef(b[ok,0],ps[ok])[0,1],"r_L,psi %.2f"%np.corrcoef(a[ok,0],ps[ok])[0,1]); h,e=np.histogram(ps[ok],bins=np.arange(90,116,2)); print(list(zip(e[:-1].astype(int),h)))
