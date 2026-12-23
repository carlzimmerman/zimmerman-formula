"""WFI20 blind, step 2 for one axis: pairs round every possible host, and the light round it.
Lengths comoving Mpc/h, masses Msun/h. usage: b2_pairs.py AXIS"""
import os, sys, ctypes, subprocess, numpy as np
from scipy.spatial import cKDTree
HERE=os.path.dirname(os.path.abspath(__file__))
OUT=os.path.abspath(os.path.join(HERE,'..','..','..','_external_data','wfi20_blind'))
ax=int(sys.argv[1]); BOX=250.; a=0.842842; h7=0.70
E=np.sqrt(0.307/a**3+0.693); HF=100*E*a        # km/s per comoving Mpc/h
P=h7/a                                          # physical Mpc (H0 70) -> comoving Mpc/h
g=np.load(os.path.join(OUT,'gal.npz')); M=g['M']; pos=g['pos'].astype(float)
i1,i2=[k for k in range(3) if k!=ax]
xy=np.mod(pos[:,[i1,i2]],BOX); z=pos[:,ax]
rng=np.random.default_rng(100+ax); ez=rng.normal(size=len(M))
hosts=np.where(M>10.6-0.55-1e-9)[0]; near=np.where(M>9.5-0.55-1e-9)[0]
t=cKDTree(xy[near],boxsize=BOX); H=[];C=[];R=[];D=[]
for s in range(0,len(hosts),20000):
    hh=hosts[s:s+20000]; l=t.query_ball_point(xy[hh],1.0*P)
    n=np.array([len(q) for q in l]); j=near[np.concatenate(l).astype(int)]; i=np.repeat(hh,n)
    d=xy[j]-xy[i]; d-=BOX*np.rint(d/BOX); dz=z[j]-z[i]; dz-=BOX*np.rint(dz/BOX)
    dv=dz*HF+pos[j,3+ax]-pos[i,3+ax]+15*(ez[j]-ez[i])
    k=(np.abs(dv)<1500)&(i!=j)
    H.append(i[k]);C.append(j[k]);R.append(np.hypot(d[k,0],d[k,1])/P*1000);D.append(np.abs(dv[k]))
H=np.concatenate(H).astype('i4');C=np.concatenate(C).astype('i4')
R=np.concatenate(R).astype('f4');D=np.concatenate(D).astype('f4')
np.savez(os.path.join(OUT,'pairs%d.npz'%ax),H=H,C=C,R=R,D=D)
print('axis',ax,'hosts',len(hosts),'pairs',len(H),flush=True)

# ---------------- light
G=4.30091e-9
CG=np.exp(np.linspace(np.log(2.2),np.log(60),400)); FG=np.sqrt(0.21622*CG/(np.log1p(CG)-CG/(1+CG)))
def conc(m,v,r):   # top speed over virial speed -> concentration
    return np.interp(v/np.sqrt(G*m/(a*r/1000)),FG,CG)
NC,NX=60,240; lc=np.linspace(np.log(2.2),np.log(60),NC); lx=np.linspace(np.log(1e-3),0,NX)
def table(xt):     # projected density of a halo with mass 1 inside r_vir = 1, cut at xt
    T=np.zeros((NC,NX)); gx,gw=np.polynomial.legendre.leggauss(80); lxx=lx+np.log(xt)
    for ic,l in enumerate(lc):
        c=np.exp(l); mc=np.log1p(c)-c/(1+c)
        for ix,x in enumerate(np.exp(lxx)):
            L=np.sqrt(max(xt*xt-x*x,0))
            if L==0: continue
            um=np.arcsinh(L/x); u=0.5*um*(gx+1); w=0.5*um*gw; r=x*np.cosh(u)
            T[ic,ix]=2*np.sum(w*x*np.cosh(u)*c**3/(4*np.pi*mc)/(c*r*(1+c*r)**2))
    return T,lxx
edges=[0,8,16,25,35,47,60]
for lo,hi in zip([60,75,95,120,150,190,240],[75,95,120,150,190,240,300]): edges+=[(lo+hi)/2,hi]
edges=np.array(edges,float)*P/1000; NA=len(edges)-1; area=np.pi*(edges[1:]**2-edges[:-1]**2)
ra=np.sqrt(0.5*(edges[1:]**2+edges[:-1]**2))
def esd(S):        # mean surface density per ring (n,NA) -> excess in the seven rings
    m=np.cumsum(S*area,1); inside=(m-0.5*S*area)/(np.pi*ra**2)
    e=inside-S; k=6+2*np.arange(7)
    return (e[:,k]*area[k]+e[:,k+1]*area[k+1])/(area[k]+area[k+1])
so=os.path.join(OUT,'lens%d.so'%ax)
subprocess.check_call(['cc','-O3','-ffast-math','-shared','-fPIC','-o',so,os.path.join(HERE,'lens.c')])
lib=ctypes.CDLL(so)
nd=lambda t:np.ctypeslib.ndpointer(t,flags='C')
I,F,Lg=ctypes.c_int,ctypes.c_double,ctypes.c_long
lib.add.argtypes=[I,nd('f8'),nd('f8'),Lg,nd('i4'),nd('i4'),nd('f8'),nd('f8'),nd('f8'),nd('f8'),nd('f8'),F,I,nd('f8'),I,I,F,F,I,F,F,F,nd('f8'),nd('f8')]
o=np.load(os.path.join(OUT,'hal.npz')); orec=o['rec']; om=o['m'].astype(float); orv=o['r'].astype(float)/1000; opos=o['pos'].astype(float)
oc=np.log(conc(om,o['v'],o['r'])); oxy=np.mod(opos[:,[i1,i2]],BOX); oz=opos[:,ax]
gm=g['m'][hosts].astype(float); gr=g['r'][hosts].astype(float); gc=np.log(conc(gm,g['v'][hosts],gr)); grec=g['rec'][hosts]
hxy=xy[hosts]; hz=z[hosts]
# other halos within 20 Mpc/h along the line, whose edge can reach 300 kpc
rmax=0.3*P; PI=[];PJ=[]
for lo,hi in ((0,.15),(.15,.3),(.3,.6),(.6,1.2),(1.2,5)):
    s=np.where((orv>lo)&(orv<=hi))[0]
    tt=cKDTree(oxy[s],boxsize=BOX)
    for b in range(0,len(hosts),20000):
        l=tt.query_ball_point(hxy[b:b+20000],rmax+2*min(hi,orv[s].max())); n=np.array([len(q) for q in l])
        j=s[np.concatenate(l).astype(int)]; i=np.repeat(np.arange(b,b+len(l)),n)
        dz=oz[j]-hz[i]; dz-=BOX*np.rint(dz/BOX); d=oxy[j]-hxy[i]; d-=BOX*np.rint(d/BOX)
        k=(np.abs(dz)<20)&(orec[j]!=grec[i])&(np.hypot(d[:,0],d[:,1])<rmax+2*orv[j])
        PI.append(i[k].astype('i4'));PJ.append(j[k].astype('i4'))
PI=np.concatenate(PI);PJ=np.concatenate(PJ); print('halo pairs',len(PI),flush=True)
res={}
for name,xt in (('main',2.),('cut',1.)):
    T,lxx=table(xt); S=np.zeros((len(hosts),NA))
    lib.add(len(hosts),hxy[:,0].copy(),hxy[:,1].copy(),len(PI),PI,PJ,oxy[:,0].copy(),oxy[:,1].copy(),om,orv,oc,BOX,NA,ra,24,NC,lc[0],lc[1]-lc[0],NX,lxx[0],lxx[1]-lxx[0],xt,T,S)
    res['oth_'+name]=esd(S).astype('f4')
    x=np.exp(lxx); cum=np.concatenate([np.zeros((NC,1)),np.cumsum(np.pi*np.diff(x**2)*(T[:,1:]+T[:,:-1])/2,1)],1)+np.pi*x[0]**2*T[:,:1]
    print(name,'projected total mass (cut at 1: should be 1)',cum[[0,30,59],-1])
    fc=np.clip((gc-lc[0])/(lc[1]-lc[0]),0,NC-1.001); ic=fc.astype(int); fc-=ic; rv=gr/1000
    def look(tab,r):
        f=np.clip((np.log(r/rv)-lxx[0])/(lxx[1]-lxx[0]),0,NX-1.0001); q=f.astype(int); f=f-q
        return (1-fc)*(tab[ic,q]*(1-f)+tab[ic,q+1]*f)+fc*(tab[ic+1,q]*(1-f)+tab[ic+1,q+1]*f)
    e=np.zeros((len(hosts),7))
    for k in range(7):
        A=0
        for b in (6+2*k,7+2*k):
            sm=(look(cum,edges[b+1])-look(cum,edges[b]))/area[b]
            e[:,k]+=(look(cum,ra[b])/(np.pi*ra[b]**2)-sm)*area[b]; A+=area[b]
        e[:,k]*=gm/A
    res['own_'+name]=e.astype('f4')
# a star mass of 1 Msun (H0 70) = 0.7 Msun/h, as a point: excess = mass/(pi R^2)
pt=h7*np.array([(area[b]/(np.pi*ra[b]**2)+area[b+1]/(np.pi*ra[b+1]**2))/(area[b]+area[b+1]) for b in 6+2*np.arange(7)])
np.savez(os.path.join(OUT,'light%d.npz'%ax),hosts=hosts,point=pt,**res)
s=(M[hosts]>10.9)&(M[hosts]<11.2)&g['cen'][hosts]
for n in res: print(n,(res[n][s].mean(0)/1e12*h7).round(2))   # Msun/pc^2, H0 70, comoving
print('stars',(pt*10**11.03/1e12*h7).round(2))
print('log m, log10 c of these centrals',np.log10(gm[s]).mean().round(3),(gc[s].mean()/np.log(10)).round(3))
