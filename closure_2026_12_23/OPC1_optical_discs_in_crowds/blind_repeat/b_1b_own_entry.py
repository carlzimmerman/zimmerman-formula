"""Are the 2MRS entries on top of a FASHI disc the disc itself? Places and distances only, no speed."""
from b_common import *
u,D,M,ls=load_2mrs(); b=M<-24; u,D,ls=u[b],D[b],ls[b]; T=cKDTree(u); out={}
for nm in ("fashi","alfalfa"):
    t=load_radio(nm); ud=unit(t.ra.values,t.dec.values); d=t.D.values; ti,j=T.query(ud); dv=70*(D[j]-d); m=(ti<np.radians(1/60))&(np.abs(dv)<1500)
    dd=ud[m]@APEX; c=np.polyfit(dd,dv[m],1); res=dv[m]-np.polyval(c,dd); print(nm,"pairs within 1 arcmin and 1500 km/s",m.sum(),"offset = %.0f x cos(angle to apex) + %.0f km/s; scatter left %.0f"%(c[0],c[1],1.4826*np.median(np.abs(res))),"; middle separation %.1f arcsec"%(np.degrees(np.median(ti[m]))*3600))
    print("   share with offset over 300 km/s %.2f"%np.mean(np.abs(dv[m])>300))
    L=T.query_ball_point(ud,2*np.sin(np.minimum(3/d,.5)/2)); r1=np.full(len(d),np.inf); r5=r1.copy(); n8=cKDTree(u*D[:,None]).query_ball_point(ud*d[:,None],8); cnt=np.zeros(len(d))
    for i,l in enumerate(L):
        l=np.array(l,int); th=2*np.arcsin(np.linalg.norm(u[l]-ud[i],axis=1)/2); dvv=np.abs(70*(D[l]-d[i])); me=(th<np.radians(1/60))&(dvv<1000)
        ok=~me&(ls[l]>t.log_star.values[i])
        for lim,ar in ((1000,r1),(500,r5)):
            s=ok&(dvv<lim); ar[i]=(th[s]*d[i]).min() if s.any() else np.inf
        k=np.array(n8[i],int); cnt[i]=(np.linalg.norm(u[k]-ud[i],axis=1)>np.radians(1/60)).sum() if len(k) else 0
    use=(d>=20)&(d<=120); N=np.load(os.path.join(HERE,"b_neighbours.npz")); c0=N[nm+"_r500"]<.5
    print("   companions used %d, with the own entry taken out to 1000 km/s %d; lone %d to %d"%((use&c0).sum(),(use&(r5<.5)).sum(),(use&~(N[nm+"_r1000"]<1)).sum(),(use&~(r1<1)).sum()))
    out.update({nm+"_cnt":cnt,nm+"_r1000":r1,nm+"_r500":r5})
np.savez(os.path.join(HERE,"b_neighbours_wide_own.npz"),**out)
