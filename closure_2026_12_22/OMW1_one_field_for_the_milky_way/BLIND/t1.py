import lib as L, time, math
from lib import *
np.set_printoptions(precision=3,suppress=True,linewidth=180)
print('GP loo rms in ln(chi2+1): %.3f'%GP['rms'],'lengths',GP['l'],'P',GP['p'])
bad=0
for i in range(0,192,8):
    v0,l,a=SP[i]; rs=10**l; U,_=nearTF(np.log(v0)+a*L.hrs(rs,RG)); bad=max(bad,abs(U-SU[i]).max())
print('nearTF recovers U, max dev',bad)
for f in FT:
    w=[]
    for k,s in SS.items():
        q=PR>=8; Mx=Mb(PR); vn=(s*Mx[0]+Mx[1])*1e-6*GN/(PR*K); v2=(law(vn*1e6/(PR*K),A0[f])*PR*K/1e6-vn)+s*WT[f][0]+WT[f][1]
        w.append(abs(np.sqrt(v2)-tab(f,'RMv',k))[q].max())
    print('K1',f,'max dev km/s',np.array(w))
for f in FT:
    r=np.array([20.,30,32.4,40,50,60,80,90,100,120,150,221.6]); Mx=Mb(r); g=law(GN*(Mx[0]+Mx[1])/(r*K)**2,A0[f])*rule6(r,f)
    h=np.exp(np.interp(np.log(r),np.log(FR),np.log(FG['B_'+f]))); print('K2',f,'g ratio-1 in %',100*(g/h-1))
D=Data()
t=time.time(); x=fitB(D,'canonical'); print(x,time.time()-t)
print('data halo V',np.exp(LH),'err',EH*np.exp(LH))
for f in FT:
    mo=formB(f); print(f,'plane',mo[0],'halo',np.exp(mo[1]),'sag',sag_of_curve(mo[2]),nearTF(mo[2]),np.exp(nearTF(mo[2])[0]))
def fr(e,t,**kw):
    D=Data(e,t,**kw); q=fit(D,lambda p:free(p),np.log([206,205,183,184,159,155]),[.02]*6); return q
for e,t in ((0,0),(2,0),(2,.05),(3,.05),(3,.1)):
    q=fr(e,t); rw=q[3]; print(e,t,np.exp(q[0]),'tot %.1f D1 %.2f H %.2f'%(q[2],rw['D1'],sum(v for k,v in rw.items() if k[0]=='H')),{k:round(v,2) for k,v in rw.items()})
