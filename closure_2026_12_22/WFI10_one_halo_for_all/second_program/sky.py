from common import *
from scipy.spatial import cKDTree
c=np.load('cat.npz'); ra,de,z,m,r=(np.array(c[k],dtype='f8') for k in ('RA','DEC','Z','LOGMSTAR','APP_MAG_R')); q=np.array(c['QUIESCENT'],bool); f=np.array(c['Z_ASSIGNED_FLAG'],int); del c
ms=(f==0)|(f==-1); u=uv(ra,de); n=len(z); print('rows',n,'measured',ms.mean(),flush=True)
ch=lambda t:2*np.sin(np.radians(t)/2)
T=cKDTree(u)
# coverage: points on a 0.1 degree grid; covered when the catalogue has >35% of its usual density within 0.15 degree
cr=T.query_ball_point(u,ch(90/3600.),return_length=True)-1        # crowding: other targets within 90 arcsec
i=np.random.default_rng(1).choice(n,20000,False); n15=T.query_ball_point(u[i],ch(.15),return_length=True); med=np.median(n15); print('median targets within 0.15 deg',med)
gd=np.arange(-18,79,.1)+.05; GP=[]
for d in gd: k=int(3600*np.cos(np.radians(d)))+1; GP.append(np.c_[(np.arange(k)+.5)*360/k,np.full(k,d)])
GP=np.concatenate(GP); nn=T.query_ball_point(uv(*GP.T),ch(.15),return_length=True); 
for s in (.2,.35,.5): print('covered area at share',s,(nn>s*med).sum()*.01,flush=True)
def cover(rr,dd): return T.query_ball_point(uv(rr,dd),ch(.15),return_length=True)>.35*med
# local share with a measured redshift within 0.25 degree
Tm=cKDTree(u[ms]); cl=np.zeros(n,'f4')
for a in range(0,n,200000): s=slice(a,a+200000); cl[s]=Tm.query_ball_point(u[s],ch(.25),return_length=True)/T.query_ball_point(u[s],ch(.25),return_length=True)
print('local share pct',np.percentile(cl,[1,10,50,90,99]),flush=True)
np.savez('sky_aux.npz',cr=cr.astype('i2'),cl=cl)
# hosts: measured, 10.6-11.7, z 0.02-0.30
h=np.flatnonzero(ms&(m>=10.6)&(m<11.7)&(z>.02)&(z<.30)); print('candidate hosts',len(h),flush=True)
D=DA(z[h]); lone=np.ones(len(h),bool); lone5=np.ones(len(h),bool); lone0=np.ones(len(h),bool)
RB=np.array([0,15,30,60,90,150,300,1200,9e9]); MB=np.array([0,17.5,18.5,19,99]); KB=np.array([0,1,2,3,99]); LB=np.array([0,.6,.7,.8,.9,1.1])
sh=np.array([8,4,4,5]); NT=np.zeros(sh); NMs=np.zeros(sh)
dg=lambda x,b: np.clip(np.digitize(x,b)-1,0,len(b)-2)
mi,ki,li=dg(r,MB),dg(cr,KB),dg(cl,LB)
PI=[];PJ=[];PR=[]
for a in range(0,len(h),2000):
    s=np.arange(a,min(a+2000,len(h))); L=T.query_ball_point(u[h[s]],2*np.sin(np.minimum(1/D[s],.1)/2)); k=np.repeat(s,[len(x) for x in L]); j=np.concatenate([np.array(x,int) for x in L]); g=j!=h[k]; k,j=k[g],j[g]
    th=2*np.arcsin(np.minimum(np.sqrt(((u[j]-u[h[k]])**2).sum(1))/2,1)); R=th*D[k]; dv=np.abs(z[j]-z[h[k]])/(1+z[h[k]])*CC; me=ms[j]; near=me&(dv<1500)
    un=(~me)&(r[j]<r[h[k]])&(R<.3)
    for arr,dm in ((lone,.15),(lone5,.5),(lone0,0.)): arr[k[(near&(m[j]>m[h[k]]-dm))|un]]=False
    # pair completeness table, all candidate hosts with z>0.05
    w=(R<1.0)&(R>.02); ix=np.ravel_multi_index((dg(np.degrees(th[w])*3600,RB),mi[j[w]],ki[j[w]],li[j[w]]),sh); NT+=np.bincount(ix,minlength=NT.size).reshape(sh); NMs+=np.bincount(ix[me[w]],minlength=NT.size).reshape(sh)
    v=near&(R>CR[0])&(m[j]>9.4); PI.append(k[v].astype('i4')); PJ.append(j[v].astype('i4')); PR.append(R[v].astype('f4'))
P=(NMs+1)/(NT+1/.8); print('pair share measured by separation bin',(NMs.sum((1,2,3))/np.maximum(NT.sum((1,2,3)),1)).round(3),'by r',(NMs.sum((0,2,3))/NT.sum((0,2,3))).round(3),'by crowding',(NMs.sum((0,1,3))/NT.sum((0,1,3))).round(3))
# host's own share
s3=sh[1:]; ix=np.ravel_multi_index((mi,ki,li),s3); A=np.bincount(ix,minlength=np.prod(s3)); B=np.bincount(ix[ms],minlength=np.prod(s3)); ph=((B+1)/(A+1/.8))[ix]
I,J,R=np.concatenate(PI),np.concatenate(PJ),np.concatenate(PR); th=np.degrees(R/D[I])*3600; pw=1/P[dg(th,RB),mi[J],ki[J],li[J]]
ok=np.ones(len(h),bool)
for t in np.arange(8)*45: ok&=cover((ra[h]+np.degrees(1/D)*np.cos(np.radians(t))/np.cos(np.radians(de[h])))%360,de[h]+np.degrees(1/D)*np.sin(np.radians(t)))
print('hosts with 1 Mpc covered',ok.mean())
np.savez('sky_hosts.npz',h=h,ra=ra[h],de=de[h],z=z[h],m=m[h],r=r[h],red=q[h],lone=lone,lone5=lone5,lone0=lone0,ph=ph[h],flag=f[h],ok=ok); np.savez('sky_pairs.npz',I=I,J=J,R=R,w=pw.astype('f4'),mj=m[J].astype('f4'))
for (a,b),(z1,z2) in zip(CLS,LZ): k=(m[h]>=a)&(m[h]<b)&(z[h]>z1)&(z[h]<z2); print('class',a,b,'hosts',k.sum(),'lone share',lone[k].mean().round(4),'lone red/blue',(k&lone&q[h]).sum(),(k&lone&~q[h]).sum())
# star mass counts per volume for the matching
bins=np.arange(8.5,12.6,.01); np.savez('sky_smf.npz',bins=bins,**{f'{a}_{b}':np.histogram(m[(z>a)&(z<b)],bins)[0] for a,b in LZ+tuple(x[:2] for x in SH)})
