# The attack: the best stream of a field run again with every star pulling on every other.
# usage: direct.py FIELD fitjson N seed ncal
import sys
_AV=sys.argv[:]; sys.argv=['x']
from fit import *
def centre(x,v,sub=2000):
    """deepest point of the stars' own potential, then a shrinking sphere"""
    n=len(x); k=np.random.default_rng(0).choice(n,min(sub,n),False); y=x[k]; pot=np.zeros(len(k))
    for i in range(0,len(k),500): pot[i:i+500]=-(1/np.sqrt(((y[i:i+500,None]-y[None])**2).sum(2)+0.04)).sum(1)
    c=y[np.argmin(pot)]; R=4.0
    while R>0.6:
        q=np.linalg.norm(x-c,axis=1)<R
        if q.sum()<30: break
        c=x[q].mean(0); R*=0.8
    q=np.linalg.norm(x-c,axis=1)<max(R,0.8); u=np.median(v[q],0); 
    for _ in range(3): w=q&(np.linalg.norm(v-u,axis=1)<40); u=v[w].mean(0) if w.sum()>10 else u
    return c,u
def bound_mass(x,v,c,u,M):
    N=len(x); s=np.linalg.norm(x-c,axis=1); o=np.argsort(s); b=np.ones(N,bool)
    for _ in range(12):
        m=np.where(b[o],1.,0.)*M/N; cm=np.cumsum(m); so=np.maximum(s[o],0.05); outer=np.cumsum((m/so)[::-1])[::-1]-m/so; pot=np.empty(N); pot[o]=-G*(cm/so+outer); nb=(0.5*((v-u)**2).sum(1)+pot<0)
        if (nb==b).all(): break
        b=nb
    return b.sum()/N*M,b
def skylike(o,ltmax=None,nmin=8,fit=True):
    """the frozen sky steps seen from the Sun (all wraps, |B|<9, distance windows)"""
    X=o['x']-SUN; d=np.linalg.norm(X,axis=1); V=X@A_SGR.T; L=np.degrees(np.arctan2(V[:,1],V[:,0]))%360; Bt=np.degrees(np.arcsin(V[:,2]/d)); lt=(360-L)%360; out=[];cnt=[]
    for lo,hi,a,b in ((30,110,30.,70.),(130,200 if ltmax is None else ltmax,60.,130.)):
        ph,rr,ee,nn=[],[],[],[]
        for x in np.arange(lo,hi,5):
            q=d[(np.abs(Bt)<9)&(lt>=x)&(lt<x+5)&(d>=a)&(d<=b)]; nn.append(len(q))
            if len(q)<nmin: continue
            if fit: c=fitmix(q,a,b,nstart=6); D=c[1]; e=c[2]/math.sqrt(max(c[0]*len(q),1.))
            else: D=q.mean(); e=q.std()/math.sqrt(len(q))
            Y=pos_from_lamtilde(np.array([x+2.5]),np.array([0.]),np.array([D])); r_,p_=rphi(Y); ph.append(p_[0]);rr.append(r_[0]);ee.append(max(e,0.05))
        out.append(turn(ph,rr,ee) if len(ph)>=4 else None); cnt.append(nn)
    a,b=out; psi=np.nan if a is None or b is None else abs((b[1]-a[1]+180)%360-180)
    return np.array([a[0] if a else np.nan,b[0] if b else np.nan,psi]),out,cnt
def relook(o):
    """give angles relative to the remnant found from the stars themselves"""
    c,u=centre(o['x'],o['v']); near=np.linalg.norm(o['x']-c,axis=1)<2; f=np.median(o['fs'][near]); q=dict(o); q['c']=c;q['u']=u;q['dphi']=o['sg']*(o['fs']-f); q['phid']=f; return q
def target(p):
    uv=(UVW[0],p[4],UVW[2]); return phase(SGR_EQ,p[0],p[1],p[2],p[3],uv),phase(LMC_EQ,49.6,262.,1.91,0.23,uv)
def back(p,w,wl,v2,dt=1.0/TU):
    n=int(math.ceil(p[7]*1e3/TU/dt)); h=p[7]*1e3/TU/n; cs,vs,cl,vl=orbit(v2,w,wl,p[8]*1e11,n,-h); return np.concatenate([cs[-1],vs[-1]])
def calibrate(p,v2,ncal,Ncal,seed,mode=1):
    """shift the start so that the dwarf, slowed or sped by what it loses, ends at the real place"""
    w0,wl=target(p); aim=w0.copy(); st=back(p,aim,wl,v2); hist=[]
    for k in range(ncal):
        o,_=simulate(v2,w0,wl,p[8]*1e11,10**p[5],p[6],p[7],Ncal,seed+k,mode=mode,dtmyr=1.5,ws_start=st); q=relook(o); e=np.concatenate([q['c']-w0[:3],q['u']-w0[3:]]); hist.append((float(np.linalg.norm(e[:3])),float(np.linalg.norm(e[3:]))))
        if np.linalg.norm(e[:3])<1.0 and np.linalg.norm(e[3:])<8: break
        aim=aim-e*0.9; st=back(p,aim,wl,v2)
    return st,hist
def report(q,p,tag=""):
    a,res,B=measure_sim(q,full=True); am,_,_=measure_sim(q,est='median',full=True); s1,o1,c1=skylike(q); s2,o2,c2=skylike(q,ltmax=185); u1=measure_sim(q,smooth=False); h20=measure_sim(q,half=20.); h30=measure_sim(q,half=30.)
    return dict(gc=a.tolist(),median=am.tolist(),sky=s1.tolist(),sky185=s2.tolist(),nosmooth=u1.tolist(),half20=h20.tolist(),half30=h30.tolist(),phiL=None if res[0] is None else res[0][1],phiT=None if res[1] is None else res[1][1],binsL=[B[0][0].tolist(),B[0][1].tolist(),B[0][2].tolist(),B[0][3].tolist(),B[0][4].tolist()],binsT=[B[1][0].tolist(),B[1][1].tolist(),B[1][2].tolist(),B[1][3].tolist(),B[1][4].tolist()],sky_counts=c1)
if __name__=="__main__":
    import time
    fj,N,sd,ncal,mode=_AV[3],int(_AV[4]),int(_AV[5]),int(_AV[6]),int(_AV[7]) if len(_AV)>7 else 1; J=json.load(open(WORK+fj)); pp=J['params']; p=mu0.copy()
    for i,n in enumerate(NAMES):
        if n in pp: p[i]=pp[n]
    v2=field("NFW2",M200=10**p[9],c=p[10]) if J['field']=="NFW2" else field(J['field']); w0,wl=target(p); t0=time.time(); CF=WORK+"cal_"+fj
    if ncal<0: # calibration only, kept for the runs that follow
        st,h=calibrate(p,v2,-ncal,3000,900+sd); json.dump(dict(st=st.tolist(),hist=h),open(CF,"w")); print("calibrated",h,"%.0f s"%(time.time()-t0)); sys.exit()
    if ncal==99: st,h=None,['start on the test path, no correction']
    elif ncal==0 and os.path.exists(CF): q_=json.load(open(CF)); st,h=np.array(q_['st']),q_['hist']
    else: st,h=calibrate(p,v2,ncal,2000,100*sd) if ncal>0 else (None,[])
    print("calibration misses (kpc, km/s)",h,"t %.0f"%(time.time()-t0),flush=True)
    os_,inf=simulate(v2,w0,wl,p[8]*1e11,10**p[5],p[6],p[7],N,sd,mode=mode,dtmyr=1.5,ws_start=st,extra_myr=60.,nsnap_extra=13); R=[]
    for o in os_:
        q=relook(o); miss=np.linalg.norm(q['c']-w0[:3]); mv=np.linalg.norm(q['u']-w0[3:]); mb,_=bound_mass(q['x'],q['v'],q['c'],q['u'],10**p[5]); r=report(q,p); r.update(t=float(o['t']),miss=float(miss),missv=float(mv),bound=float(mb)); R.append(r)
        print("t %+6.1f miss %5.1f kpc %5.1f km/s bound %.2e gc"%(o['t'],miss,mv,mb),np.round(r['gc'],1),"median",np.round(r['median'],1),"sky",np.round(r['sky'],1),flush=True)
    k=int(np.argmin([r['miss'] for r in R])); k0=int(np.argmin([abs(r['t']) for r in R])); q=relook(os_[k])
    np.savez(WORK+"direct_%s_%d_%d.npz"%(fj.replace('.json',''),mode,sd),x=q['x'].astype('f4'),v=q['v'].astype('f4'),c=q['c'],u=q['u'],dphi=q['dphi'],p=p,phid=q['phid'],sg=q['sg'],fs=q['fs'])
    json.dump(dict(fit=J,seed=sd,N=N,mode=mode,cal=h,nearest=R[k],now=R[k0],all=[{a:b for a,b in r.items() if a in('t','miss','missv','bound','gc','median','sky','sky185')} for r in R],secs=time.time()-t0),open(WORK+"direct_%s_%d_%d.json"%(fj.replace('.json',''),mode,sd),"w"))
    print("NEAREST t %+.1f"%R[k]['t'],json.dumps({a:b for a,b in R[k].items() if not a.startswith('bins')}),"\nL bins phi",R[k]['binsL'][0],"\n n",R[k]['binsL'][3],"\n r",np.round(R[k]['binsL'][1],1),"\nT bins phi",R[k]['binsT'][0],"\n n",R[k]['binsT'][3],"\n r",np.round(R[k]['binsT'][1],1),"\n done %.0f s"%(time.time()-t0),flush=True)
