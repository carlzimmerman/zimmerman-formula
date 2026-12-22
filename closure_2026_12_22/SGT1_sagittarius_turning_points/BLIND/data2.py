from measure import *
import time
z=np.load(WORK+"rrl.npz"); lt,B,d=z['lt'],z['B'],z['d']; rng=np.random.default_rng(20261222)
ARMS={'L':(30,110,30.,70.),'T':(130,200,60.,130.)}
def bins(arm): lo,hi,a,b=ARMS[arm]; return [(x,x+5) for x in np.arange(lo,hi,5)],a,b
def sel(arm,bmax=9.):
    bb,a,b=bins(arm); k=(np.abs(B)<bmax)&(d>=a)&(d<=b); return [(x+2.5,d[k&(lt>=x)&(lt<y)],B[k&(lt>=x)&(lt<y)]) for x,y in bb],a,b
def conv(l0,D,beta=0.): X=pos_from_lamtilde(np.array([l0]),np.array([beta]),np.array([D])); r,p=rphi(X); return r[0],p[0]
def measure_sky(sm,a,b,nboot=1000,scale=1.0,min_n=8,verbose=True,beta0=True,half=25.,seed=1,rule='n'):
    rng=np.random.default_rng(seed); cen=[]; boots=[]
    for l0,x,bt in sm:
        if len(x)<min_n: continue
        c=fitmix(x,a,b,nstart=8)
        if rule=='fn' and c[0]*len(x)<min_n: continue
        bs=np.array([fitmix(rng.choice(x,len(x)),a,b,x0=c) for _ in range(nboot)])
        w=c[0]*np.exp(-0.5*((x-c[1])/c[2])**2)/c[2]/2.5066; bg=(1-c[0])*x**c[3]; bg/= ((b**(c[3]+1)-a**(c[3]+1))/(c[3]+1)); m=w/(w+bg)
        mb=0. if beta0 else float(np.sum(m*bt)/np.sum(m))
        lo,hi=np.percentile(bs[:,1],[16,84]); cen.append((l0,len(x),c[0],c[1],c[2],c[3],(hi-lo)/2,float(np.sum(m*bt)/np.sum(m)),mb)); boots.append(bs)
    cen=np.array(cen); rp=np.array([conv(q[0],q[3]*scale,q[8]) for q in cen]); dr=np.array([(conv(q[0],q[3]*scale+0.5,q[8])[0]-conv(q[0],q[3]*scale-0.5,q[8])[0]) for q in cen])
    e=np.maximum(cen[:,6]*np.abs(dr),0.05)
    t=turn(rp[:,1],rp[:,0],e,half=half,full=True)
    if verbose:
        print(" lt    n    f     D     sig   alpha  eD   <B>  |  r     phi    e")
        for q,v,ee in zip(cen,rp,e): print("%5.1f %4d %.2f %6.2f %5.2f %6.2f %5.2f %5.1f | %6.2f %7.2f %.2f"%(q[0],q[1],q[2],q[3],q[4],q[5],q[6],q[7],v[0],v[1],ee))
        print("turn:",t)
    T=[]
    for k in range(nboot):
        rr=np.array([conv(q[0],bs[k,1]*scale,q[8]) for q,bs in zip(cen,boots)]); tt=turn(rr[:,1],rr[:,0],e,half=half)
        T.append(tt if tt else (np.nan,np.nan))
    return t,np.array(T),cen,rp,e
if __name__=="__main__":
    t0=time.time(); res={}
    for arm in 'LT':
        sm,a,b=sel(arm); print("ARM",arm); t,T,cen,rp,e=measure_sky(sm,a,b,nboot=int(sys.argv[1]) if len(sys.argv)>1 else 1000); res[arm]=(t,T); print("boot mean, std, nan:",np.nanmean(T,0),np.nanstd(T,0),np.isnan(T[:,0]).sum(), "time %.1f"%(time.time()-t0),flush=True)
        np.savez(WORK+"sky_%s.npz"%arm,T=T,cen=cen,rp=rp,e=e,t=np.array(t[:2]))
    dphi=res['T'][0][1]-res['L'][0][1]; psi=abs((dphi+180)%360-180); PS=np.abs((res['T'][1][:,1]-res['L'][1][:,1]+180)%360-180)
    print("r_L %.2f +- %.2f  r_T %.2f +- %.2f  psi %.2f +- %.2f"%(res['L'][0][0],np.nanstd(res['L'][1][:,0]),res['T'][0][0],np.nanstd(res['T'][1][:,0]),psi,np.nanstd(PS)))
