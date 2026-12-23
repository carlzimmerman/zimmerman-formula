"""AFTER THE FACT: ordinary things that could make b and a. Sizes in units of b."""
from b_common import *
import sys,json
foot=sys.argv[1]; a0=A0[foot]; Q=samples(); cub=Cubes(); RAD=("fashi","alfalfa"); res={}
o=Q["optical"]["t"]; B={n:prep(n,q["t"],raw(n,q["t"],a0)) for n,q in Q.items()}
def go(P,sel,lone,y,cb=cub): return fit(P,sel&lone,[y],cb),fit(P,sel,[y],cb)
def line(lab,f,ref=None):
    t=f"{lab:58s} b {f[0].val[0]:+.4f}+-{f[0].err[0]:.4f} ({f[0].n})  a {f[1].val[0]:+.4f}+-{f[1].err[0]:.4f}"
    if ref: t+=f" | same discs before: b {ref[0].val[0]:+.4f} a {ref[1].val[0]:+.4f} | change b {f[0].val[0]-ref[0].val[0]:+.4f} a {f[1].val[0]-ref[1].val[0]:+.4f}"
    print(t,flush=True); res[lab]=[f[0].val[0],f[0].err[0],f[1].val[0],f[1].err[0]]
def jj(F): return join([f[0] for f in F]),join([f[1] for f in F])
q=Q["optical"]; U,L,y=q["use"],q["lone"],q["y"]; ref=go(B["optical"],U,L,y); line("optical main",ref)
rr=jj([go(B[n],Q[n]["use"],Q[n]["lone"],Q[n]["y"]) for n in RAD]); line("radio main",rr)
print("1. STAR MASSES")
kpc=o.D/(1+o.zc)*1e3*np.pi/180/3600; col=np.clip(o.col.values,-.2,1.2); size=np.log10(o.r_sma50*kpc).values; edge=np.log10(o.sma_sb26*kpc).values
sb=(o.r0+5*np.log10(o.r_sma50)+2.5*np.log10(o.ba)).values; ser=o.sersic.values
E={"colour":poly(col,2),"size":poly(size,2)+poly(edge,2),"surface brightness":poly(sb,2),"sersic":poly(ser,2)}; E["all four"]=sum(E.values(),[])
rw=raw("optical",o,a0)
for k,v in E.items(): line("optical, terms added: "+k,go(prep("optical",o,rw,extra=v),U,L,y),ref)
lw=0.4*(3.24-(22.5-2.5*np.log10(np.maximum(o.flux_w1.values,1))-2.699-0.18*o.ebv.values-5*np.log10(o.D.values*(1+o.zc.values)*1e5)))+np.log10(.6)
g=np.abs(lw-o.log_star.values)<0.8; T=o[g].reset_index(drop=True); lwg=lw[g]; Bg=prep("optical",T,raw_optical(T,a0))
Uw=U[g]; print("   WISE less Bell star mass: middle %+.3f, spread %.3f"%(np.median(lwg-T.log_star),1.4826*np.median(np.abs(lwg-T.log_star-np.median(lwg-T.log_star)))))
r2=go(Bg,Uw,L[g],y[g]); PW=prep("optical",T,raw_optical(T,a0,lwg),ls=lwg); fw=go(PW,Uw,L[g],y[g]); line("optical, WISE light for star mass",fw,r2)
line("optical, WISE + colour, size, brightness, sersic",go(prep("optical",T,raw_optical(T,a0,lwg),ls=lwg,extra=[c[g] for c in E["all four"]]),Uw,L[g],y[g]),r2)
def alt(P,v): z=S(); z.__dict__.update(P.__dict__); z.m=v; return z
line("   dex per y of (WISE less Bell)",go(alt(Bg,lwg-T.log_star.values),Uw,L[g],y[g]))
line("   dex per y of colour",go(alt(B["optical"],col),U,L,y)); line("   dex per y of half-light size",go(alt(B["optical"],size),U,L,y))
for n in Q:
    t=Q[n]["t"]; d=0.05
    if n=="optical": k=(raw_optical(o,a0)-raw_optical(o,a0,o.log_star.values+d))/d; kg=(raw_optical(o,a0)-raw_optical(o,a0,dgas=d))/d
    else: k=(raw_radio(t,a0)-raw_radio(t.assign(log_star=t.log_star+d),a0))/d; kg=(raw_radio(t,a0)-raw_radio(t.assign(log_gas=t.log_gas+d),a0))/d
    if n=="optical": kk=k
    print("   %s: law's log speed per dex of star mass %.2f, of gas %.2f; star masses too high in crowds by %.3f dex per y would make all of b"%(n,np.median(k),np.median(kg),-fit(B[n],Q[n]["use"]&Q[n]["lone"],[Q[n]["y"]],None,0).val[0]/np.median(k)))
us,zs,ls=load_sdss(); sk=cKDTree(us); F=[];R=[];X=[]
for n in RAD:
    t=Q[n]["t"]; d=t.D.values; ti,j=sk.query(unit(t.ra.values,t.dec.values)); ok=(ti<np.radians(10/3600))&(np.abs(C*zs[j]-70*d)<1000); dl=np.where(ok,ls[j]-t.log_star.values,0); md=np.median(dl[ok]); ok&=np.abs(dl-md)<.8
    t2=t[ok].reset_index(drop=True); q2=Q[n]; a=(q2["use"][ok],q2["lone"][ok],q2["y"][ok]); P0=prep(n,t2,raw_radio(t2,a0)); t3=t2.assign(log_star=t2.log_star+dl[ok]-md)
    R.append(go(P0,*a)); F.append(go(prep(n,t3,raw_radio(t3,a0)),*a)); X.append(go(alt(P0,dl[ok]),*a))
line("radio, SDSS star masses",jj(F),jj(R)); line("   dex per y of (SDSS less file)",jj(X))
print("2. GAS")
X=[]
for n in RAD:
    P=S(); P.__dict__.update(B[n].__dict__); t=Q[n]["t"]; P.m=t.usual_gas_excess.values
    P.T=np.array(mass_terms(t.log_star.values,steps(t.log_star.values))+poly(np.log10(t.D.values),3)+[(t.dec.values>DEC0)*1.]).T; X.append(go(P,Q[n]["use"],Q[n]["lone"],Q[n]["y"]))
gx=jj(X); line("radio, dex per y of the unusual gas",gx)
f=prep("optical",o,raw_optical(o,a0,dgas=gx[1].val[0]*np.where(U,y,0))); line("optical, gas follows that slope",go(f,U,L,y),ref)
f=prep("optical",o,raw_optical(o,a0,dgas=-0.3*np.where(U,y,0))); line("optical, gas falls 0.3 dex per y (by hand)",go(f,U,L,y),ref)
F=[go(prep_radio(Q[n]["t"].assign(usual_gas_excess=np.random.default_rng(1).normal(size=len(Q[n]["t"]))),raw_radio(Q[n]["t"],a0)),Q[n]["use"],Q[n]["lone"],Q[n]["y"]) for n in RAD]; line("radio, unusual gas not taken out",jj(F),rr)
print("3. RANDOM MOTIONS (distances off by 300 km/s where y is in its top third, 150 elsewhere; ten draws, masses and rings moved, neighbours recounted)")
u,D2,M,l2=load_2mrs(); bg=M<-24; T8=cKDTree((u*D2[:,None])[bg]); rng=np.random.default_rng(8); V=[]
for it in range(10):
    F=[]
    for n in RAD:
        t=Q[n]["t"]; d=t.D.values; use=Q[n]["use"]; yy=Q[n]["y"]; top=yy>np.percentile(yy[use],67); e=np.maximum(d+rng.normal(size=len(d))*np.where(top,300,150)/70,8.); s=np.log10(e/d)
        t2=t.assign(D=e,log_star=t.log_star+2*s,log_gas=t.log_gas+2*s,ring_kpc=t.ring_kpc*e/d); us2=use&(e>=20)&(e<=120); c=T8.query_ball_point(unit(t.ra.values,t.dec.values)*e[:,None],8,return_length=True)*1.
        F.append(go(prep_radio(t2,raw_radio(t2,a0)),us2,Q[n]["lone"],ylog(nbar(e,c,us2)),None))
    j=jj(F); V.append([j[0].val[0],j[1].val[0]])
V=np.array(V); print("   radio b middle %+.4f a %+.4f, scatter %.4f %.4f; change from main b %+.4f a %+.4f"%(*V.mean(0),*V.std(0,ddof=1),V[:,0].mean()-rr[0].val[0],V[:,1].mean()-rr[1].val[0]))
print("4. NEIGHBOUR CATALOGUE'S LIMIT")
F=[];R=[]
for n in RAD:
    t=Q[n]["t"]; d=t.D.values; p=unit(t.ra.values,t.dec.values)*d[:,None]; b2=M<-24.5; c=cKDTree((u*D2[:,None])[b2]).query_ball_point(p,8,return_length=True)*1.
    F.append(go(B[n],Q[n]["use"],Q[n]["lone"],ylog(nbar(d,c,Q[n]["use"]))))
line("radio, neighbours brighter than -24.5",jj(F),rr)
for cut in (11.0,):
    b=(ls>cut)&(zs<.125); zz=zs; db=com(zz[b]); sel=(zz[b]>.02)&(zz[b]<.115); rho=sel.sum()/(.2073*4/3*np.pi*(com(.115)**3-com(.02)**3)); N=np.load(os.path.join(HERE,"b_neighbours.npz")); cov=N["optical_cov"]
    T1=cKDTree(us[b]*db[:,None]); c=T1.query_ball_point(unit(o.ra.values,o.dec.values)*o.D.values[:,None],8,return_length=True)*1.; c-=(cKDTree(us[b]).query(unit(o.ra.values,o.dec.values))[0]<np.radians(6/3600))
    line("optical, neighbours above 11.0",go(B["optical"],U,L,ylog(np.maximum(c,0)/(rho*2144.66*np.maximum(cov,.05)))),ref)
print("5. SATELLITES HIDDEN AMONG THE LONE")
for r in (1.5,2.0,3.0):
    line(f"radio, lone out to {r} Mpc",jj([go(B[n],Q[n]["use"],~(Q[n]["r1000"]<r),Q[n]["y"]) for n in RAD]))
    line(f"optical, lone out to {r} Mpc",go(B["optical"],U,~(Q["optical"]["r1000"]<r),y))
def host(ud,v,m,ds,relz):   # any SDSS galaxy heavier than the disc within 1 Mpc and 1000 km/s
    out=np.zeros(len(ud),bool); w=zs<.13; un,vn,mn=us[w],C*zs[w],ls[w]
    for i,l in enumerate(cKDTree(un).query_ball_point(ud,2*np.sin(np.minimum(1/ds,.5)/2))):
        l=np.array(l,int); th=np.linalg.norm(un[l]-ud[i],axis=1); out[i]=((np.abs(vn[l]-v[i])/relz[i]<1000)&(mn[l]>m[i]+.1)&(th>np.radians(10/3600))).any()
    return out
h=host(unit(o.ra.values,o.dec.values),C*o.zc.values,o.log_star.values,(o.D/(1+o.zc)).values,1+o.zc.values)
line("optical, no heavier SDSS galaxy of any mass near",go(B["optical"],U,L&~h,y),ref); print("   share of the LONE with one: %.2f"%h[U&L].mean()); hh=h*1.
line("   that share, per y",go(alt(B["optical"],hh),U,L,y))
st=fit(B["optical"],U&L,[hh,y],cub); print("   among the LONE: step of those with a hidden heavier one %+.4f+-%.4f, slope on y beside it %+.4f+-%.4f"%(st.val[0],st.err[0],st.val[1],st.err[1]))
F=[];R=[]
for n in RAD:
    t=Q[n]["t"]; ud=unit(t.ra.values,t.dec.values); d=t.D.values; ins=np.isfinite(sk.query(ud,k=6,distance_upper_bound=.01)[0][:,5]); us2=Q[n]["use"]&ins&(d>95); h=host(ud,70*d,t.log_star.values,d,np.ones(len(d)))
    R.append(go(B[n],us2,Q[n]["lone"],Q[n]["y"],None)); F.append(go(B[n],us2,Q[n]["lone"]&~h,Q[n]["y"],None)); print("   ",n,"beyond 95 Mpc under SDSS:",us2.sum(),"share of LONE with a hidden heavier one %.2f"%h[us2&Q[n]["lone"]].mean())
line("radio beyond 95 Mpc, no heavier SDSS galaxy near",jj(F),jj(R))
print("6. STAR MASS OF THE DISC (own y slope in halves)")
for n in Q:
    t=Q[n]["t"]; mm=np.median(t.log_star[Q[n]["use"]]); line(f"{n} lighter half",go(B[n],Q[n]["use"]&(t.log_star<mm).values,Q[n]["lone"],Q[n]["y"])); line(f"{n} heavier half",go(B[n],Q[n]["use"]&(t.log_star>=mm).values,Q[n]["lone"],Q[n]["y"]))
json.dump(res,open(os.path.join(HERE,f"b_4_attacks_{foot}.json"),"w"),indent=1)
