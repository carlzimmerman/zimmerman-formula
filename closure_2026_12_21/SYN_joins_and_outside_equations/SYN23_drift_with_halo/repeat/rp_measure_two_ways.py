"""Same stars, two fits: mine (rotation about any axis) and SYN22's own (turning about the axis + in/out + over the pole). python3 -B rp_measure_two_ways.py <star files in $RP_SCRATCH>"""
from rp_lib import *
def syn22(X,V,W,lo=40.,hi=120.):
    r=np.sqrt((X*X).sum(1)); k=(r>lo)&(r<hi); X,V,W,r=X[k],V[k],W[k],r[k]; n=X/r[:,None]; ph=np.stack([-n[:,1],n[:,0],0*r],1); th=np.cross(ph,n); A=np.concatenate([np.repeat(np.eye(3)[None],len(X),0),ph[:,:,None],n[:,:,None],th[:,:,None]],2); w=np.sqrt(W); c=np.linalg.lstsq((A*w[:,None,None]).reshape(-1,6),(V*w[:,None]).ravel(),rcond=None)[0]; return -c[:3]
np.seterr(all="ignore")
for n in sys.argv[1:]:
    z=np.load(f"{SCR}/{n}.npz"); x,v,w=z["x"],z["v"],z["w"]; r=np.linalg.norm(x,axis=1); k=(r>40)&(r<120); pm=-(w[k]@v[k])/w[k].sum()
    for nm,u in (("rotation off (mine)",drift(x,v,w)),("SYN22's fit",syn22(x,v,w)),("plain mean",pm),("line of sight",drift(x,v,w,kind="gc"))): print(n,nm,round(float(np.linalg.norm(u)),2),lb(u))
