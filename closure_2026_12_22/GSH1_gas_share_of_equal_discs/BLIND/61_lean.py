from core import *
from scipy.optimize import minimize
C=pd.read_pickle('calib.pkl')
fD=10**(.5*0)
# gas from FASHI flux at the galaxy's own distance
C['mgF']=C.fm+L3+2*np.log10(C.D/C.fD); C['mtF']=np.log10(10**C.ms+10**C.mgF); C['xF']=C.mgF-C.ms-usual(np.clip(C.mtF,8,None))
C['evt']=np.maximum(C.ev,3.3)
def ml(d,inc='inc',x='x',tilt=0.,label='',weight=True,mass=False):
    X=np.log10(d.W50/(2*np.sin(np.radians(d[inc])))).values-L150; Y=np.log10(d.v).values-L150; xx=d[x].values
    e2=((d.evt/d.v)**2+(d.eW/d.W50)**2+(tilt*np.pi/180/np.tan(np.radians(d[inc])))**2).values/np.log(10)**2 if weight else np.full(len(d),.02**2)
    A=np.c_[np.ones(len(X)),X,xx]
    if mass: A=np.c_[A,d.mt-10]
    def f(p,idx=slice(None)):
        s2=e2[idx]+np.exp(2*p[-1]); r=Y[idx]-A[idx]@p[:-1]; return .5*np.sum(np.log(s2)+r*r/s2)
    def clipfit(idx):
        p0=np.r_[-.03,.95,0,np.zeros(A.shape[1]-3),np.log(.02)]
        for _ in range(3):
            q=minimize(f,p0,args=(idx,),method='Nelder-Mead',options=dict(maxiter=4000,xatol=1e-5,fatol=1e-5)); p0=q.x
            r=Y[idx]-A[idx]@p0[:-1]; s=np.sqrt(e2[idx]+np.exp(2*p0[-1])); k=np.abs(r)<4*s; idx=idx[k]
        return p0,len(idx)
    p,n=clipfit(np.arange(len(d))); rg=np.random.default_rng(0)
    o=[]
    for _ in range(40):
        o.append(clipfit(rg.integers(0,len(d),len(d)))[0])
    print('%-52s n %3d level %.3f slope %.3f lean %.4f +- %.4f own %.3f'%(label,n,p[0],p[1],p[2],np.std(o,0)[2],np.exp(p[-1])),flush=True)
sel=(C.inc>=45)&(C.inc<=80)&(C.eW<.1*C.W50)&(C.snr>=15)&(C.mt>9)&(C.mt<11.5)
u=C[sel&C.used]; ml(u,label='in used list, weighted'); ml(u,tilt=3,label='same, tilt error 3'); ml(u,weight=False,label='same, equal weights'); ml(u,x='xF',label='same, gas from FASHI flux')
ml(C[sel],label='all, weighted'); ml(C[sel&(C.D>15)&C.used],label='used, D>15'); 
k=(C.inop>=45)&(C.inop<=80)
ml(C[sel&C.used&k],label='used, both tilts, gas tilt'); ml(C[sel&C.used&k],inc='inop',tilt=4,label='used, both tilts, ATLAS tilt'); k2=k&(np.abs(C.inc-C.inop)<=10); ml(C[sel&C.used&k2],label='used, tilts agree, gas tilt'); ml(C[sel&C.used&k2],inc='inop',tilt=4,label='used, tilts agree, ATLAS tilt')
ml(u,mass=True,label='used, mass as extra')
u=C[(C.inc>=40)&(C.inc<=80)&C.used]; ml(u,label='used, tilt 40-80, no other cut')
