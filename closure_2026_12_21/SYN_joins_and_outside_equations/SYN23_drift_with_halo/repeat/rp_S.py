"""SYN23 blind repeat, reading S: halos of tracers that bend and are stripped (tree gravity), settled start.
python3 -B rp_S.py shoot <can|alt> <case>        find the start (coarse), then one full run       -> parts/S_<ft>_<case>.json
python3 -B rp_S.py run <can|alt> <case> <tag> [n= dt= th= seed= like=]   one run from the start already found for <like or case>
python3 -B rp_S.py alone <can|alt> ;  python3 -B rp_S.py textbook"""
from rp_lib import *
import json,time
P=HERE+"/parts"; os.makedirs(P,exist_ok=True)
CASE={"main":{},"cl_hi":dict(mc=1.25,cn="cl_hi"),"cl_lo":dict(mc=.75,cn="cl_lo"),"mw_hi":dict(mw=1.1,mn="mw_hi"),"mw_lo":dict(mw=.9,mn="mw_lo"),"v_hi":dict(dv=24),"v_lo":dict(dv=-24),
 "alone":dict(mc=3.2/4.07,cn="cl_alone"),"stream":dict(mc=6.73/4.07,cn="cl_stream"),"rc":dict(rc=1,mn="mw_rc"),"beta":dict(beta=.5),"far13":dict(far=1.3),"clR3":dict(clR3=1),"cl2rt":dict(rtf=2.),"mw250":dict(cut=250.),"seed2":{}}
def target(o): s=1+o.get("dv",0)/np.hypot(VR0,VT0); return VR0*s,VT0*s
def setup(ft,o,D_):
    bM=mw_ball(o.get("mw",1.),ft if o.get("rc") else None); bC=cl_ball(4.07e9*o.get("mc",1.)); hM=m_halo(ft,o.get("mn","mw"),bM,o.get("cut",400.)); full=m_halo(ft,o.get("cn","cl"),bC); tM=np.interp(D_,R,hM+m_ball(bM,R)); mt=full+m_ball(bC,R); q=mt/R**3-2*tM/D_**3; rt=float(np.exp(np.interp(0,-q[R>5],LR[R>5]))) # q falls with R
    hC=m_halo(ft,o.get("cn","cl"),bC,rt*o.get("rtf",1.),R3only=bool(o.get("clR3"))); return bM,bC,hM,hC,rt
def simulate(bM,bC,hM,hC,D_,vt,n=(100000,25000),ns=0,dt=5.,th=.75,eps=1.,seed=11,beta=0.,tmax=7000.,log=None,start=None,made=None,box=None):
    """run from the farthest point (rest in/out, sideways vt) until the Clouds pass outward through today's distance. No ball: bM None (textbook)."""
    g=np.random.default_rng(seed); has=bM is not None; bm=m_ball(bM,R) if has else 0*R; bc=m_ball(bC,R) if has else 0*R
    x1,v1,m1,S1=make_halo(bm,hM,n[0],g); x2,v2,m2,S2=make_halo(bc,hC,n[1],g); s,sv,sw=make_stars(pot(bm+S1.m),ns,g,beta) if ns else (np.zeros((0,3)),np.zeros((0,3)),np.zeros(0))
    if made: x1,v1,m1,x2,v2,m2,s,sv,sw=made(g)
    x1-=(m1@x1)/m1.sum(); v1-=(m1@v1)/m1.sum(); x2-=(m2@x2)/m2.sum(); v2-=(m2@v2)/m2.sum()
    MB=np.array([bM[0].sum(),bC[0].sum()]) if has else np.zeros(2); M1,M2=MB[0]+m1.sum(),MB[1]+m2.sum(); f=M2/(M1+M2); d0,u0=(np.array([D_,0,0]),np.array([0,vt,0])) if start is None else start
    X=np.ascontiguousarray(np.r_[x1-f*d0,x2+(1-f)*d0]); V=np.r_[v1-f*u0,v2+(1-f)*u0]; M=np.r_[m1,m2]; s=np.ascontiguousarray(s-f*d0); sv=sv-f*u0; c=np.array([-f*d0,(1-f)*d0]); w=np.array([-f*u0,(1-f)*u0]); N1=len(m1); c0=[np.linalg.norm(x1,axis=1),np.linalg.norm(x2,axis=1)]; core=[np.flatnonzero(c0[0]<8),N1+np.flatnonzero(c0[1]<5)]
    if box: X+=f*d0; s+=f*d0; c+=f*d0          # SYN22's control: Milky Way at the middle of a box of half-width 320 kpc
    if has: B=[Ball(lambda r:m_ball(bM,r)),Ball(lambda r:m_ball(bC,r))]
    def acc():
        a=np.empty_like(X); sa=np.empty_like(s); L.gravity(len(X),X,M if not box else np.where(np.abs(X).max(1)<box,M,1e-12),len(s),s,G,eps,th,a,sa); ca=np.zeros((2,3))
        if has:
            for k in (0,1): r=B[k].pull(c[k],X,M,a); ca[k]-=r/MB[k]; 
            if len(s):
                for k in (0,1): B[k].pull(c[k],s,None,sa)
            q=np.zeros((1,3)); B[0].pull(c[0],np.ascontiguousarray(c[1:2]),None,q); ca[1]+=q[0]; ca[0]-=q[0]*MB[1]/MB[0]
        if box:                                    # outside the box: pulled by all the mass as one point, pulling nobody (as that program did)
            com=X.mean(0) if np.ptp(M)==0 else (M@X)/M.sum()
            for Y,A_ in ((X,a),(s,sa)): k=np.abs(Y).max(1)>=box-20; b_=Y[k]-com; A_[k]=-(G*M.sum()/(b_*b_).sum(1)**1.5)[:,None]*b_
        return a,sa,ca
    def centre():
        if has:  # the Clouds: ball and own tracers within 8 kpc of it (the ball alone swings about in its small halo by some km/s)
            y=c[1].copy()
            for _ in range(2): q=X[N1:]-y; k=np.flatnonzero((q*q).sum(1)<64.); mk=M[N1:][k]; tm=mk.sum()+MB[1]; y=(mk@X[N1:][k]+MB[1]*c[1])/tm
            return c[0].copy(),w[0].copy(),y,(mk@V[N1:][k]+MB[1]*w[1])/tm
        return np.median(X[core[0]],0),V[core[0]].mean(0),np.median(X[core[1]],0),V[core[1]].mean(0)
    mom=lambda:(M[:,None]*V).sum(0)+(MB[:,None]*w).sum(0)
    h=dt/TU; a,sa,ca=acc(); T=0.; H=[]; p0=mom(); t0=time.time(); passed=False; info=dict(M1=M1,M2=M2,start_D=float(np.linalg.norm(d0)),start_vt=float(vt),n=list(n),ns=len(s),dt=dt,th=th,eps=eps,seed=seed); vmax=0; pm=0
    while T<tmax:
        V+=h/2*a; w+=h/2*ca; X+=h*V; c+=h*w
        if len(s): sv+=h/2*sa; s+=h*sv
        a,sa,ca=acc(); V+=h/2*a; w+=h/2*ca; T+=dt
        if len(s): sv+=h/2*sa
        A,VA,C_,VC=centre(); d=C_-A; u=VC-VA; q=np.linalg.norm(d); vr=u@d/q; H.append([T,q,vr,np.sqrt(max(u@u-vr*vr,0))]); pm=max(pm,np.linalg.norm(mom()-p0)) if len(H)%10==0 else pm; vmax=max(vmax,np.linalg.norm(VC))
        if log and len(H)%40==0: print(f"  t {T:.0f} d {q:.1f} vr {vr:.1f} vt {H[-1][3]:.1f}  {time.time()-t0:.0f} s",file=log,flush=True)
        if not passed and len(H)>2 and vr>0 and q<150:
            passed=True; k=np.argmin([z[1] for z in H]); e=np.array(H[-3:]); i=np.argmin(e[:,1]); # closest pass by energy-free local fit: use the step just before, with its in/out speed
            z=e[i]; ar=(ca[1]-ca[0])@d/q if has else -G*(np.interp(q,R,S1.m)+np.interp(q,R,S2.m))/q**2; vt_=z[3]; k_=vt_**2/z[1]+ar; tt=-z[2]/k_; dp=z[1]+z[2]*tt/2; vp=vt_*z[1]/dp; info.update(peri=float(dp),v_peri=float(vp),t_peri=T,a_rad=float(ar)); vt_e=dp*vp/D0; info["est"]=[float(vp**2-vt_e**2+2*ar*(D0-dp)),float(vt_e)]
        if passed and q>=D0 or (passed and T>info["t_peri"]+250): break
    if not passed: info["fail"]="never came near"; return info,H,None
    if q<D0 or info["peri"]>D0-.1: info["crossed"]=False; return info,H,None
    y=(q-D0)/vr; info["crossed"]=True      # step back inside the last step to today's distance
    for Z,W,Q in ((X,V,a),(s,sv,sa),(c,w,ca)): Z-=y*W; W-=y*Q
    A,VA,C_,VC=centre(); d=C_-A; u=VC-VA; q=np.linalg.norm(d); vr=u@d/q; info.update(t_today=T-y*TU,d=float(q),vr=float(vr),vt=float(np.sqrt(u@u-vr*vr)),momentum_error=float(max(pm,np.linalg.norm(mom()-p0))/(M2*vmax)),wall_s=time.time()-t0)
    O=turn(d,u); r1=np.linalg.norm(X-A,axis=1); r2=np.linalg.norm(X-C_,axis=1); own=np.arange(len(X))>=N1; info["clouds_halo_inside_50_own_all_start"]=[float(M[own&(r2<50)].sum()),float(M[r2<50].sum()),float(np.interp(50,R,S2.m))]; info["clouds_halo_inside_20_own_start"]=[float(M[own&(r2<20)].sum()),float(np.interp(20,R,S2.m))]; info["mw_halo_inside_20_50_100_200_now_start"]=[[float(M[~own&(r1<z)].sum()) for z in (20,50,100,200)],[float(np.interp(z,R,S1.m)) for z in (20,50,100,200)]]
    i=core[0]; info["disc_minus_inner_tracers"]=float(np.linalg.norm(VA-np.average(V[i],0,M[i])))
    st=None
    if len(s):
        sx,su=(s-A)@O.T,(sv-VA)@O.T; info.update(table(sx,su,sw)); st=(sx,su,sw); hf=[drift(sx[k::2],su[k::2],sw[k::2]) for k in (0,1)]; info["star_noise"]=float(np.linalg.norm(hf[0]-hf[1])/2); Tx=(X[~own]-A)@O.T; Tv=(V[~own]-VA)@O.T; k=np.linalg.norm(Tx,axis=1)<130; info["against_own_halo_40_120"]=(lambda z:[float(np.linalg.norm(z))]+lb(z))(drift(Tx[k],Tv[k],M[~own][k]))
        z=drift(sx,su,sw); info["vector_40_120"]=z.tolist()
    return info,H,st
def save(name,info,H,st=None): info["path"]=[[round(float(z),2) for z in h] for h in H[::20]+H[-1:]]; json.dump(info,open(f"{P}/{name}.json","w")); st and np.savez(f"{SCR}/{name}.npz",x=st[0],v=st[1],w=st[2])
def shoot(ft,case,log):
    o=CASE[case]; vr,vt=target(o); y0=np.array([vr**2,vt]); far=o.get("far",1.)
    if case!="main" and os.path.exists(f"{P}/start_{ft}_main.json"): z=json.load(open(f"{P}/start_{ft}_main.json")); p=np.log([z["D"],z["D"]*z["vt"]])
    else: p=np.log([230.,230.*77.5]) if ft=='can' else np.log([208.,208.*86.])
    J0=J=None; best=None; PT=[]
    for it in range(16):
        D_=float(np.exp(p[0])); vt0=float(np.exp(p[1]-p[0])); b=setup(ft,o,D_); info,H,_=simulate(*b[:4],D_,vt0,seed=11,**({} if case=="main" else dict(n=(60000,15000),th=.85)))
        if "est" not in info: print("no pass",D_,vt0,H[-1],file=log,flush=True); p[0]-=.15; continue
        y=np.array([info["vr"]**2,info["vt"]]) if info["crossed"] else np.array(info["est"]); err=y-y0; print(f"it {it} D {D_:.1f} vt0 {vt0:.2f} rt {b[4]:.1f} peri {info['peri']:.2f} v {info['v_peri']:.1f} est {info['est'][0]:.0f} {info['est'][1]:.1f} got {info.get('vr')} {info.get('vt')} t {info.get('t_today')}",file=log,flush=True)
        PT.append((p.copy(),y)); V_=vt0
        if J0 is None: gm=2*G*(b[2]+m_ball(b[0],R))[np.searchsorted(R,D_)]/D_*.8; J0=np.array([[gm-2*vt0**2,2*vt0**2-2*vt**2],[-20.,vt]])
        # straight-line fit to the runs so far, held near the hand-made slope J0 (single runs scatter by a few km/s)
        q=np.array([a-p for a,_ in PT]); Y=np.array([b for _,b in PT]); wt=np.exp(-.5*(q/.12)**2).prod(1); sc=np.array([800.,3.]); Rg=np.diag([1/.25**2,1/.25**2]); A1=np.c_[np.ones(len(q)),q]; J=np.empty((2,2)); y_=np.empty(2)
        for a in (0,1):
            pr=np.r_[0,J0[a]]; Li=np.diag([1e-9,(sc[a]/(abs(J0[a]).max()*.03))**2/1.,(sc[a]/(abs(J0[a]).max()*.03))**2/1.]); z=np.linalg.solve(A1.T@(wt[:,None]*A1)+Li*.01,A1.T@(wt*Y[:,a])+.01*Li@pr); y_[a]=z[0]; J[a]=z[1:]
        err=y_-y0
        if info["crossed"] and abs(info["vr"]-vr)<3.5 and abs(info["vt"]-vt)<2.5: best=(D_,vt0); break
        st=-np.linalg.solve(J,err); st*=min(1,.3/np.abs(st).max()); p=p+st
    assert best,"no start found"; json.dump(dict(D=best[0],vt=best[1],J=J.tolist(),rt=b[4]),open(f"{P}/start_{ft}_{case}.json","w")); return best
def go(ft,case,tag,log,like="main",n=500000,dt=2.5,th=.7,seed=21,ns=96000,D_=None,vt=None,tries=5):
    """full run; if the pair misses today's speeds by more than 3.8 km/s the start is put right by the hand-made slope (or a fit to the tries) and the run done again"""
    o=CASE[case]; z=json.load(open(f"{P}/start_{ft}_{like}.json")); D_,vt=(D_ or z["D"]),(vt or z["vt"]); wr,wt=target(o)
    try: a_,b_=[json.load(open(f"{P}/H_{ft}_{c}.json")) for c in (case,"main")]; k=a_["start_D"]/b_["start_D"]; D_,vt=D_*k,vt*a_["start_speed"]/b_["start_speed"]      # first guess: the shift seen in the stiff paths
    except Exception: pass
    p=np.log([D_,D_*vt]); T=[]
    for it in range(int(tries)):
        D_=float(np.exp(p[0])); vt=float(np.exp(p[1]-p[0])); b=setup(ft,o,D_); info,H,st=simulate(*b[:4],D_,vt,n=(int(n*.82)//2*2,int(n*.18)//2*2),ns=ns,dt=dt,th=th,seed=seed,beta=o.get("beta",0.)); info.update(ft=ft,case=case,tag=tag,rt=b[4]); y=np.array([info["vr"]**2,info["vt"]]) if info.get("crossed") else np.array(info["est"])
        T.append([D_,vt,float(y[0]),float(y[1])]+([info[k_][0] for k_ in("3d_40_120","s22_40_120","gc_40_120")] if st else [])); print("try",it,T[-1],info.get("vr"),"wanted",wr,wt,file=log,flush=True); info["tries"]=T
        if st: save(f"S_{ft}_{case}{tag}",info,H,st)
        if info.get("crossed") and abs(info["vr"]-wr)<3.8 and abs(info["vt"]-wt)<3.8: break
        gm=2*G*(b[2]+m_ball(b[0],R))[np.searchsorted(R,D_)]/D_*.8; J=np.array([[gm-2*vt**2,2*vt**2-2*wt**2],[-20.,wt]]); step=-np.linalg.solve(J,y-[wr**2,wt]); step*=min(1,.25/np.abs(step).max()); p=p+step
    if tag=="" and case=="main" and st: json.dump(dict(D=D_,vt=vt,rt=b[4]),open(f"{P}/start_{ft}_main.json","w"))
    show(info,log); return info
def show(i,log): print({k:i[k] for k in i if k in("start_D","start_vt","rt","t_today","peri","vr","vt","momentum_error","3d_40_120","s22_40_120","gc_40_120","sun_40_120","3d_80_120","star_noise","disc_minus_inner_tracers","clouds_halo_inside_50_own_all_start","mw_halo_inside_20_50_100_200_now_start","against_own_halo_40_120","wall_s")},file=log,flush=True)
if __name__=="__main__":
    np.seterr(all="ignore"); kw={a.split("=")[0]:a.split("=")[1] for a in sys.argv if "=" in a}; ar=[a for a in sys.argv[1:] if "=" not in a]; kw={k:(v if k=="like" else float(v)) for k,v in kw.items()}
    kw.pop('v2',0); kw.pop('v3',0)
    for k in("n","seed","ns","tries"): 
        if k in kw: kw[k]=int(kw[k])
    log=sys.stdout
    if ar[0]=="shoot": shoot(ar[1],ar[2],log)
    if ar[0]=="run": go(ar[1],ar[2],ar[3] if len(ar)>3 else "",log,**kw)
