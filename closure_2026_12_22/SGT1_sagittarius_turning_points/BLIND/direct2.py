# direct sum with a sturdier start: the miss is split into a time shift (start earlier or later) and an orbit shift (6 numbers), both corrected step by step
# usage: direct2.py cal FITJSON nit Ncal seed   |  direct2.py run FITJSON seed N [mode 1 direct, 0 shells on the test path]
import sys; _e=sys.argv[:]; sys.argv=["x"]
from direct import *
import compare_sky as cs_, time
W0=lambda: None
def load(fj):
    J=json.load(open(WORK+fj)); pp=J['params']; p=mu0.copy()
    for i,n in enumerate(NAMES):
        if n in pp: p[i]=pp[n]
    v2=field("NFW2",M200=10**p[9],c=p[10]) if J['field']=="NFW2" else field(J['field']); return J,p,v2
def backT(T,p,w,wl,v2,dt=1.0/TU):
    n=int(math.ceil(T*1e3/TU/dt)); h=T*1e3/TU/n; cs,vs,cl,vl=orbit(v2,w,wl,p[8]*1e11,n,-h); return np.concatenate([cs[-1],vs[-1]])
def go(p,v2,w0,wl,T,st,N,seed,nsn=25,ext=60.):
    os_,inf=simulate(v2,w0,wl,p[8]*1e11,10**p[5],p[6],T,N,seed,mode=1,dtmyr=1.5,ws_start=st,extra_myr=ext,nsnap_extra=nsn); Q=[relook(o) for o in os_]; e=np.array([np.concatenate([q['c']-w0[:3],q['u']-w0[3:]]) for q in Q]); t=np.array([o['t'] for o in os_]); sc=np.linalg.norm(e[:,:3],axis=1)/1.5+np.linalg.norm(e[:,3:],axis=1)/15; k=int(np.argmin(sc)); return Q,t,e,sc,k
if __name__=="__main__":
    kind,fj=_e[1],_e[2]; J,p,v2=load(fj); w0,wl=target(p); CF=WORK+"cal2_"+fj; t0=time.time()
    if kind=="cal":
        nit,Nc,sd=int(_e[3]),int(_e[4]),int(_e[5]); aim=w0.copy(); T=p[7]; best=None
        for i in range(nit):
            st=backT(T,p,aim,wl,v2); Q,t,e,sc,k=go(p,v2,w0,wl,T,st,Nc,sd+i); ms=measure_sim(Q[k]); print("try",i,"T %.3f"%T,"nearest at t %+.1f: %.1f kpc %.1f km/s score %.2f"%(t[k],np.linalg.norm(e[k,:3]),np.linalg.norm(e[k,3:]),sc[k]),"numbers",np.round(ms,1),"%.0f s"%(time.time()-t0),flush=True)
            tot=sc[k]+abs(t[k])/20
            if best is None or tot<best[0]: best=(tot,T,st.tolist(),float(t[k]),float(sc[k])); json.dump(dict(T=T,st=st.tolist(),t=float(t[k]),score=float(sc[k])),open(CF,"w"))
            if sc[k]<1.2 and abs(t[k])<12: break
            aim=aim-0.8*e[k]; T=T+t[k]/1e3
        print("kept",best[0],best[1],best[3:]); open(CF+".done","w").write("1")
    else:
        sd,N=int(_e[3]),int(_e[4]); C=json.load(open(CF)); st=np.array(C['st']); T=C['T']; Q,t,e,sc,k=go(p,v2,w0,wl,T,st,N,sd); q=Q[k]; mb,_=bound_mass(q['x'],q['v'],q['c'],q['u'],10**p[5]); r=report(q,p); print(J['field'],J['variant'],J['data'],"M0 %.2e a %.2f T %.2f ML %.2f"%(10**p[5],p[6],T,p[8]),"seed",sd,"N",N,"nearest t %+.1f miss %.1f kpc %.1f km/s bound now %.2e"%(t[k],np.linalg.norm(e[k,:3]),np.linalg.norm(e[k,3:]),mb))
        for nm in ("gc","median","half20","half30","sky","sky185"): print("  %-7s"%nm,np.round(r[nm],1),"chi2 %.2f"%chi2(np.array(r[nm]),p,DATA['mine'][0],[math.hypot(a,b) for a,b in zip(DATA['mine'][1],ACC)]))
        for arm in 'LT': b=r['bins'+arm]; print("  ",arm,"phi",[int(x) for x in b[0]],"\n     n  ",b[3],"\n     r  ",[int(round(x)) for x in b[1]])
        near=[k2 for k2 in range(len(t)) if abs(t[k2]-t[k])<=16]; allm=np.array([measure_sim(Q[k2]) for k2 in near]); print("   numbers within 15 Myr of that moment: median",np.round(np.nanmedian(allm,0),1),"spread",np.round(np.nanstd(allm,0),1),"none",int(np.isnan(allm[:,2]).sum()),"of",len(near)); cs=cs_.summary(cs_.table(q['x'],verbose=False)); print("   whole arms sim-sky",{a:round(b,2) for a,b in cs.items()},"%.0f s"%(time.time()-t0),flush=True)
        json.dump(dict(fit=J,T=T,seed=sd,N=N,t=float(t[k]),miss=float(np.linalg.norm(e[k,:3])),missv=float(np.linalg.norm(e[k,3:])),bound=float(mb),rep=r,near_median=np.nanmedian(allm,0).tolist(),near_sd=np.nanstd(allm,0).tolist(),arms=cs),open(WORK+"d2_%s_%d.json"%(fj.replace('.json',''),sd),"w"))
        np.savez(WORK+"d2_%s_%d.npz"%(fj.replace('.json',''),sd),x=q['x'].astype('f4'),v=q['v'].astype('f4'),c=q['c'],u=q['u'],dphi=q['dphi'],p=p,phid=q['phid'],sg=q['sg'])
