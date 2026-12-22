# variants of the sky measurement: which choice makes the angle?
from data2 import *
def psi_of(tL,tT): return abs((tT[1]-tL[1]+180)%360-180)
def run(name,bmax=9.,beta0=True,nb=150,half=25.,mode='galacto',min_n=8,scale=1.0,smooth=True,unw=False,windows=None,lo_T=130,rec=4,shift=0.):
    out={};T={}
    for arm in 'LT':
        sm,a,b=sel(arm,bmax)
        if windows and arm in windows:
            lo,hi,a,b=windows[arm]; k=(np.abs(B)<bmax)&(d>=a)&(d<=b); sm=[(x+2.5,d[k&(lt>=x)&(lt<x+5)],B[k&(lt>=x)&(lt<x+5)]) for x in np.arange(lo,hi,5)]
        if shift:
            lo,hi,a,b=ARMS[arm]; k=(np.abs(B)<bmax)&(d>=a)&(d<=b); sm=[(x+2.5,d[k&(lt>=x)&(lt<x+5)],B[k&(lt>=x)&(lt<x+5)]) for x in np.arange(lo+shift,hi,5)]
        t,TT,cen,rp,e=measure_sky(sm,a,b,nboot=nb,scale=scale,min_n=min_n,verbose=False,beta0=beta0,half=half)
        if mode=='helio' or unw or not smooth or rec!=4:
            if mode=='helio':
                x,y,ee=cen[:,0],cen[:,3],np.maximum(cen[:,6],0.05)
            else: x,y,ee=rp[:,1],rp[:,0],e
            if unw: ee=np.ones_like(ee)
            tt=turn(x,y,ee,half=half,smooth=smooth,ntimes=rec)
            if tt is None: t=None
            elif mode=='helio': r,p=conv(tt[1],tt[0]*scale); t=(r,p,tt)
            else: t=tt
        out[arm]=t; T[arm]=TT
    if out['L'] is None or out['T'] is None: print("%-38s none"%name, out,flush=True); return
    PS=np.abs((T['T'][:,1]-T['L'][:,1]+180)%360-180)
    print("%-38s rL %.2f (%.1f) rT %.2f (%.1f) psi %.2f | boot med rT %.2f psi %.2f sd %.2f nan %d"%(name,out['L'][0],out['L'][1],out['T'][0],out['T'][1],psi_of(out['L'],out['T']),np.nanmedian(T['T'][:,0]),np.nanmedian(PS),np.nanstd(PS),np.isnan(PS).sum()),(out['L'][2],out['T'][2]) if mode=='helio' else '',flush=True)
run("base"); run("helio parabola D(lt), then converted",mode='helio'); run("beta of the stars",beta0=False); run("unweighted parabola",unw=True)
run("not centred again",rec=0); run("centred once",rec=1); run("|B|<5",bmax=5.); run("|B|<13",bmax=13.); run("half 20",half=20.); run("half 30",half=30.); run("half 15",half=15.)
run("distances x1.03",scale=1.03); run("distances x0.97",scale=0.97); run("distances x0.95",scale=0.95); run("min n 4",min_n=4); run("bins shifted 2.5",shift=2.5); run("T window 70-130",windows={'T':(130,200,70.,130.)}); run("T window 60-120",windows={'T':(130,200,60.,120.)})
