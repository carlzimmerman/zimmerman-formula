"""Neighbour counts and flags, saved once. No speed is used here."""
from b_common import *
out={}; J=3.0
def flags(ud,vd,md,dscale,un,vn,mn,own_as,relz):
    """nearest heavier big neighbour across the line of sight, within 1000 and 500 km/s"""
    tr=cKDTree(un); r1=np.full(len(ud),np.inf); r5=r1.copy(); own=np.zeros(len(ud),bool); odd=0
    ang=np.minimum(3.0/dscale,0.5); L=tr.query_ball_point(ud,2*np.sin(ang/2))
    for i,l in enumerate(L):
        if not l: continue
        l=np.array(l); th=2*np.arcsin(np.minimum(np.linalg.norm(un[l]-ud[i],axis=1)/2,1)); dv=np.abs(vn[l]-vd[i])/(relz[i])
        me=(th<np.radians(own_as/3600))&(dv<300); own[i]=me.any(); odd+=((th<np.radians(own_as/3600))&(dv>=300)&(dv<1000)&(mn[l]>md[i])).any()
        ok=(~me)&(mn[l]>md[i]); r=th*dscale[i]
        for lim,ar in ((1000,r1),(500,r5)):
            s=ok&(dv<lim)
            if s.any(): ar[i]=r[s].min()
    return r1,r5,own,odd
# radio with 2MRS
u,D,M,ls=load_2mrs(); big=M<-24; u,D,ls=u[big],D[big],ls[big]; T=cKDTree(u*D[:,None]); print("2MRS big neighbours",len(D))
for nm in ("fashi","alfalfa"):
    t=load_radio(nm); ud=unit(t.ra.values,t.dec.values); d=t.D.values
    r1,r5,own,odd=flags(ud,70*d,t.log_star.values,d,u,70*D,ls,60,np.ones(len(d)))
    cnt=T.query_ball_point(ud*d[:,None],8,return_length=True).astype(float)
    ti,_=cKDTree(u).query(ud,k=1); dv0=70*(D[_]-d); me=(ti<np.radians(60/3600))&(np.abs(dv0)<300)&(np.abs(D[_]-d)<8)
    # own entry out of the count (one nearest entry on the sky)
    cnt-=me; out[nm+"_cnt"]=cnt; out[nm+"_r1000"]=r1; out[nm+"_r500"]=r5
    for s,q in (("near",-25),("far",25)): out[f"{nm}_cnt_{s}"]=T.query_ball_point(ud*np.maximum(d+q,0)[:,None],8,return_length=True).astype(float)
    use=(d>=20)&(d<=120); print(nm,"own entries",own.sum(),"heavier entry within 1 arcmin but 300-1000 km/s off",odd,"| used",use.sum(),"mean count",cnt[use].mean())
    m2=(ti<np.radians(60/3600))&use; print("  offset of matched entries, km/s: 16/50/84",np.percentile(dv0[m2],[16,50,84]).round(0))
# optical with SDSS
us,zs,ls=load_sdss(); sky=cKDTree(us); rad=2*np.sin(np.radians(.6)/2)
def covered(v): return np.isfinite(sky.query(v,k=6,distance_upper_bound=rad,workers=2)[0][:,5])
rng=np.random.default_rng(3); v=rng.normal(size=(300000,3)); v/=np.linalg.norm(v,axis=1)[:,None]; fs=covered(v).mean()
b=(ls>10.75)&(zs<.125); ub,zb,lb=us[b],zs[b],ls[b]; db=com(zb); T=cKDTree(ub*db[:,None])
s=(zb>.02)&(zb<.115); vol=fs*4/3*np.pi*(com(.115)**3-com(.02)**3); rho=s.sum()/vol; print("SDSS covered share of sky %.4f, big %d, density %.3e per Mpc3, ball holds %.2f"%(fs,b.sum(),rho,rho*4/3*np.pi*512))
o=load_optical(); uo=unit(o.ra.values,o.dec.values); d=o.D.values; z=o.zc.values
r1,r5,own,odd=flags(uo,C*z,o.log_star.values,d/(1+z),ub,C*zb,lb,6,1+z); out["optical_r1000"]=r1; out["optical_r500"]=r5; print("optical",len(o),"own entries",own.sum(),"odd",odd)
g=rng.normal(size=(150,3)); g/=np.linalg.norm(g,axis=1)[:,None]; g*=8*((np.arange(150)+.5)/150)[:,None]**(1/3)
ti,j=cKDTree(ub).query(uo); me=(ti<np.radians(6/3600))&(np.abs(C*(zb[j]-z)/(1+z))<300)
dlo,dhi=com(.02),com(.125)
for nm,q in (("",0),("_near",-25),("_far",25)):
    p=uo*(d+q)[:,None]; cnt=T.query_ball_point(p,8,return_length=True).astype(float)-(me if q==0 else 0)
    x=(p[:,None]+g).reshape(-1,3); rr=np.linalg.norm(x,axis=1); cov=((rr>dlo)&(rr<dhi)&covered(x/rr[:,None])).reshape(len(p),-1).mean(1)
    out["optical_cov"+nm]=cov; out["optical_n"+nm]=cnt/(rho*4/3*np.pi*512*np.maximum(cov,.05))
np.savez(os.path.join(HERE,"b_neighbours.npz"),**out)
Q=samples()
for nm,q in Q.items():
    use=q["use"]; print("%-8s all %d used %d lone %d companions %d neither %d | y 5/50/95 %s"%(nm,len(use),use.sum(),(use&q["lone"]).sum(),(use&q["comp"]).sum(),(use&~q["lone"]&~q["comp"]).sum(),np.percentile(q["y"][use],[5,50,95]).round(2)),"| placebo used",q["use_near"].sum(),q["use_far"].sum())
