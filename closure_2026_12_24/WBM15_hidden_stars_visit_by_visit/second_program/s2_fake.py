"""Second program, step 2: the finder on fake positions only (real times, angles, stated errors)."""
from s2_lib import *
A=load(); X=design(A); G=A["S_phot_g_mean_mag"]; b=bins(G); g=np.random.default_rng(1501); n,m=A["ok"].shape; print(n,"stars, visits",A["cnt"].min(),A["cnt"].max(),"blocks",np.median(A["blk"].max(1)+1),"pairs",len(A["pair"]))
base=A["S_pmra"][:,None]*A["t"]*A["s"]+A["S_pmdec"][:,None]*A["t"]*A["c"]+A["S_parallax"][:,None]*A["f"]
def run(w,full=False): return go(A,X,w,full)
for name in ("smooth","rough"):
    if name=="smooth": e=np.hypot(A["e"],.05)*g.standard_normal((n,m))
    else:
        com=np.take_along_axis(g.standard_t(4,(n,m))*.05,A["blk"],1); e=A["e"]*g.standard_t(4,(n,m))+com
    w=np.where(A["ok"],base+e,0); o=run(w,True); k=middle(o["D"],b); D=o["D"]/k[b]; f=firm(X,w,A["e"],o,A["blk"],np.flatnonzero(D>LINE),k[b]); sg=g.choice([-1.,1.],(n,m)); r=o["r9"]/np.sqrt(np.clip(1-o["lev"],.3,1))*np.take_along_axis(sg,A["blk"],1); t=run(np.where(A["ok"],r,0)); Dt=t["D"]/middle(t["D"],b)[b]
    print(name,"middles",np.round(k,2),"pass %.4f firm %.4f; sign turns say %.4f; dropped visits %.4f; straight path back: middle of |motion error|/stated-by-fit"%((D>LINE).mean(),(f>FIRM).mean(),(Dt>LINE).mean(),1-o["use"].sum()/A["ok"].sum()),np.round(np.median(np.abs(o["p5"][:,2]-A["S_pmra"])),4))
    ang=g.uniform(0,2*np.pi,n); size=g.uniform(3,15,n)*np.sqrt(np.einsum("nii->n",o["cb"])/2); bx,by=size*np.cos(ang),size*np.sin(ang); w2=np.where(A["ok"],w+A["t"]**2/2*(bx[:,None]*A["s"]+by[:,None]*A["c"]),0); q=run(w2); back=((q["p7"][:,5]*bx+q["p7"][:,6]*by).sum())/(size**2).sum(); D2=q["D"]/k[b]; z=size/np.sqrt(np.einsum("nii->n",o["cb"])/2); print("   planted bends come back at %.3f; found: "%back,[(a,round(float((D2[(z>=a)&(z<a+2)]>LINE).mean()),3)) for a in (3,5,7,9,12)])
