"""D1: how often does a true A = 1 or 0 give numbers as low as the real ones? python3 d1_false.py CASE FIRST LAST | print
CASE plain: noise model of the analysis; het: noise size and correlation differ per galaxy; pub: all ordinary effects at published size; adv: all of them, every uncertain one pushed 1 error in the direction that lowers A"""
import sys,json,os,glob,time,numpy as np,d1_core as D,d1_effects as E,d1_run as R
REAL=dict(clean=-.21,beyond=-.91); NH=lambda x,r:(.11*np.exp(.5*r.normal()),r.uniform(.97,.995))
def motion(a,b): f=E.decl(a,b); g=E.four; return lambda x,A,r:g(x,A,r) if x["n"] in E.DRIFT_YES+E.DRIFT_MAYBE else f(x,A,r)
PUB=[E.M("molecular gas 7 %"),E.M("helium and metals"),E.layer("h10"),E.M("gas beyond the last point"),motion(14,7),E.los(1.),E.efe(.003,1.),E.warp(),E.bar(),E.stream(),E.grad_scatter(),E.scale("D",1.1),E.scale("i",1.1)]
CASES=dict(plain={},het=dict(noise=NH),pub=dict(eff=E.tot(*PUB),noise=NH))
def adv():
    """the direction of each uncertain size is read from the single runs (truth 1, noise-free): sum over both samples"""
    s=lambda n:R.summ(n)[1][0].sum(); g=lambda n:E.gradient(n); L=[E.M("molecular gas 16 %"),E.M("helium and metals"),(lambda x,A,r:.7*E.layer("h10")(x,A,r)+.3*E.layer("2h")(x,A,r)),E.los(1.),E.warp(1 if R.summ("warps, all to edge-on")[1][1].sum()<R.summ("warps, all to face-on")[1][1].sum() else -1),E.bar(),E.stream(),E.grad_scatter(),E.scale("D",1.1),E.scale("i",1.1)]; w=["molecular 16 %","layer 1.3 x thicker","warps one-sided"]
    for up,dn,fu,fd in (("true gradient .055","true gradient .005",E.gradient(.055),E.gradient(.005)),("stars 1.5 x thicker","stars half as thick",E.M("stars 1.5 x thicker"),E.M("stars half as thick")),("dispersion falling 16 to 6 km/s","dispersion 12 km/s",motion(16,6),motion(12,12))):
        k=s(up)<s(dn); L.append(fu if k else fd); w.append(up if k else dn)
    if s("gas beyond the last point")<0: L.append(E.M("gas beyond the last point")); w.append("gas beyond")
    if s("HI mass +10 %")<0: L.append(E.M("gas mass +10 %")); w.append("HI +10 %")
    else: L.append(E.M("gas mass +10 %",-1.)); w.append("HI -10 %")
    k=s("external field .0061")<0; L+= [E.efe(.0061)] if k else []; w+=["external field"]*k; b=s("corrected curves still half smeared")<0; w+=["half smeared"]*b; print("adverse choice:",w,flush=True); o=dict(eff=E.tot(*L),noise=NH)
    if b: o["beam"]=E.beamfac(.5)
    return o
if __name__=="__main__":
    if sys.argv[1]!="print":
        c,a,b=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); f=os.path.join(D.HERE,"parts",f"false_{c}.json"); o=json.load(open(f)) if os.path.exists(f) else {}; k=adv() if c=="adv" else CASES[c]; t=time.time()
        for s in range(a,b):
            for A in (1,0):
                if f"{A} {s}" in o: continue
                try: r=D.ana(D.speeds(A,1000+s,q=.65,**k)); o[f"{A} {s}"]=[[r[z]["A"][0],r[z]["q"][0],r[z]["la"][0]] for z in ("clean","beyond")]
                except np.linalg.LinAlgError: o[f"{A} {s}"]=None
            if s%5==4 or s==b-1: json.dump(o,open(f,"w"))
        print(c,a,b,round(time.time()-t),flush=True)
    else:
        for c in ("plain","het","pub","adv"):
            f=os.path.join(D.HERE,"parts",f"false_{c}.json")
            if not os.path.exists(f): continue
            o=json.load(open(f))
            for A in (1,0):
                v=np.array([q for i,q in o.items() if i.startswith(f"{A} ") and q])[:,:,0]; n=len(v); lo=(v<=np.array([REAL["clean"],REAL["beyond"]])); m,s=v.mean(0),v.std(0,ddof=1)
                print(f"{c:6s} truth {A}: {n} sets | clean {m[0]:+.2f} scatter {s[0]:.2f}, at or below -0.21: {lo[:,0].sum()}, real is {(REAL['clean']-m[0])/s[0]:+.1f} scatters, {(REAL['clean']-m[0])/np.hypot(s[0],.29):+.1f} with .29 | beyond {m[1]:+.2f} scatter {s[1]:.2f}, at or below -0.91: {lo[:,1].sum()}, {(REAL['beyond']-m[1])/s[1]:+.1f} scatters, {(REAL['beyond']-m[1])/np.hypot(s[1],.26):+.1f} with .26 | both {(lo.all(1)).sum()}")
                if len(sys.argv)>2: D.log([("clean",m[0],s[0],f"{lo[:,0].sum()} of {n} at or below"),("beyond",m[1],s[1],f"{lo[:,1].sum()} of {n} at or below")],"simulated sets",f"{c} truth {A}")
