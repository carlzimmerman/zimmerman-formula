import sys; _c=sys.argv[:]; sys.argv=["x"]
from direct import *
import compare_sky as cs_
f=_c[1]; J=json.load(open(WORK+f)); pp=J['params']; p=mu0.copy()
for i,n in enumerate(NAMES):
    if n in pp: p[i]=pp[n]
v2=field("NFW2",M200=10**p[9],c=p[10]) if J['field']=="NFW2" else field(J['field']); w0,wl=target(p); o,inf=simulate(v2,w0,wl,p[8]*1e11,10**p[5],p[6],p[7],12000,int(_c[2]) if len(_c)>2 else 50,dtmyr=2.0)
a,res,B=measure_sim(o,full=True); print("GC way",np.round(a,1),"top angles (abs)", [round(float(o['sg']*s*t[1]+o['phid']),1) for s,t in zip((1,-1),res)])
lt,Bt,d=cs_.seen(o['x'],0); r,ph=rphi(o['x']); dp=o['dphi']
for arm,(lo,hi,aa,bb),sgn in (('L',(30,110,30.,70.),1),('T',(130,200,60.,130.),-1)):
    print(arm,"  lt | in |B|<9 & window: n  Dfit sig f | mean med | first-wrap stars in |B|<9: n  D | all lat n D <B> sB | r phi from Dfit | from first wrap all lat"); P1=[];P2=[]
    for l in np.arange(lo,hi,5):
        k=(lt>=l)&(lt<l+5); q=k&(np.abs(Bt)<9)&(d>=aa)&(d<=bb); fw=k&(sgn*dp>30)&(sgn*dp<260); fb=fw&(np.abs(Bt)<9); c=fitmix(d[q],aa,bb,nstart=6) if q.sum()>=8 else np.full(5,np.nan)
        R1=rphi(pos_from_lamtilde(np.array([l+2.5]),np.array([0.]),np.array([c[1]]))) if q.sum()>=8 else (np.array([np.nan]),)*2; R2=rphi(pos_from_lamtilde(np.array([l+2.5]),np.array([0.]),np.array([d[fw].mean()]))) if fw.sum()>=8 else (np.array([np.nan]),)*2
        P1.append((R1[1][0],R1[0][0],max(c[2]/math.sqrt(max(1,c[0]*q.sum())),.05) if q.sum()>=8 else np.nan)); P2.append((R2[1][0],R2[0][0],d[fw].std()/math.sqrt(max(1,fw.sum())) if fw.sum()>=8 else np.nan))
        print("  %5.1f | %4d %5.1f %4.1f %.2f | %5.1f %5.1f | %4d %5.1f | %4d %5.1f %5.1f %4.1f | %5.1f %6.1f | %5.1f %6.1f"%(l+2.5,q.sum(),c[1],c[2],c[0],d[q].mean() if q.any() else np.nan,np.median(d[q]) if q.any() else np.nan,fb.sum(),d[fb].mean() if fb.any() else np.nan,fw.sum(),d[fw].mean() if fw.any() else np.nan,Bt[fw].mean() if fw.any() else np.nan,Bt[fw].std() if fw.any() else np.nan,R1[0][0],R1[1][0],R2[0][0],R2[1][0]))
    for nm,PP in (("sky way",P1),("first wrap, all latitudes, from the Sun",P2)):
        PP=np.array(PP); g=np.isfinite(PP).all(1); print("   turn",nm,turn(PP[g,0],PP[g,1],PP[g,2]))
