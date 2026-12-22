"""WFI3 second program: true space. Halo mass and companions inside R200 for blue and red centrals of equal star mass, in both simulations."""
from sp_attack_common import *
G=4.30091e-6   # kpc (km/s)^2 / Msun
um=load_um(C); si=load_simba(C); d=np.load(C+'/um.npz')
# UniverseMachine gives virial mass, radius and largest circular speed: put on M200 of the critical density with an NFW halo
Mv,Rv,Vm=um.m200,um.r*um.a,d['v'].astype(float); vv2=G*Mv/Rv; cg=np.geomspace(1.5,60,400); mu=lambda c:np.log(1+c)-c/(1+c); rat=.2162*cg/mu(cg); c=np.interp(Vm**2/vv2,rat,cg)
rhoc=3*(um.H/1000)**2/(8*np.pi*G); xg=np.geomspace(.2,1.2,300); 
dens=lambda x:Mv*mu(c*x)/mu(c)/(4/3*np.pi*(x*Rv)**3)
lo,hi=np.full(len(Mv),.2),np.full(len(Mv),1.3)
for _ in range(40): mid=(lo+hi)/2; big=dens(mid)>200*rhoc; lo=np.where(big,mid,lo); hi=np.where(big,hi,mid)
um.M=Mv*mu(c*lo)/mu(c); um.R=lo*Rv; si.M=si.m200; si.R=si.r*si.a
if __name__=='__main__':
    B={'UM':pickle.load(open(C+'/bu.pkl','rb')) if os.path.exists(C+'/bu.pkl') else None,'Simba':pickle.load(open(C+'/bs.pkl','rb'))}
    rng=np.random.default_rng(5); Hs=halo_score(um,B['UM'],rng); K=6 if len(sys.argv)<3 else int(sys.argv[2])
    sets=[('UM light halos',um,link_labels(um,B['UM'],sky,rng,STEPS[ib],Hs)),('UM own colours',um,colour(B['UM'],um.ssfr)),('Simba g-r',si,colour(B['Simba'],-si.gr)),('Simba star form.',si,colour(B['Simba'],si.ssfr))]
    print('companions: galaxies above the cut of the sample, inside R200 in three dimensions, lighter or heavier than the central alike; M in units of 10^12 Msun; far sample cut 10.0 unless named')
    for si_,(n,z0,z1,mc) in enumerate(SAMPLES):
        print('\n==',n,'companions above',mc); 
        cache={}
        for lab,s,L in sets:
            b=B[s.name][si_]; m=b['m']; bl=L[si_]; ce=np.where(s.cen&(m>10.6)&(m<=11.7)&(s.M>1e11))[0]
            if s.name not in cache:
                co_=np.where(m>mc)[0]; T=cKDTree(np.mod(s.pos[co_],s.L)%s.L,boxsize=s.L); q=T.query_ball_point(np.mod(s.pos[ce],s.L)%s.L,s.R[ce]/s.a/1000,return_sorted=False); nn=np.array([len(x) for x in q]); j=co_[np.concatenate(q).astype(int)]; i=np.repeat(np.arange(len(ce)),nn); k=j!=ce[i]; i,j=i[k],j[k]
                dx=s.pos[j]-s.pos[ce[i]]; dx-=s.L*np.round(dx/s.L); rr=np.sqrt((dx**2).sum(1))*s.a*1000/s.R[ce[i]]; dv=s.vel[j]-s.vel[ce[i]]+s.H*s.a*dx; s1=np.sqrt((dv**2).sum(1)/3)/np.sqrt(G*s.M[ce[i]]/s.R[ce[i]]); cache[s.name]=(ce,i,j,rr,s1)
            ce,i,j,rr,s1=cache[s.name]; N=np.bincount(i,minlength=len(ce)).astype(float); bb=bl[ce]; mm=m[ce]; M=s.M[ce]/1e12
            for a,c_ in BLUE:
                k=(mm>a)&(mm<=c_); kb,kr=k&bb,k&~bb
                # reds reweighted to the blue star masses, 0.05 dex
                e=np.arange(a,c_+.049,.05); hb=np.histogram(mm[kb],e)[0]; hr=np.histogram(mm[kr],e)[0]; w=np.where(hr>0,hb/np.maximum(hr,1),0)[np.clip(np.digitize(mm,e)-1,0,len(e)-2)]
                av=lambda x,k_,w_=None: np.average(x[k_],weights=None if w_ is None else w_[k_])
                # reds matched to the blue halo masses (0.1 dex) as well, any star mass in the class
                lM=np.log10(M*1e12); eM=np.arange(11,15.6,.1); h1=np.histogram(lM[kb],eM)[0]; h2=np.histogram(lM[kr],eM)[0]; wm=np.where(h2>0,h1/np.maximum(h2,1),0)[np.clip(np.digitize(lM,eM)-1,0,len(eM)-2)]; cov_=h1[h2>0].sum()/max(h1.sum(),1)
                boot=[]; ib_,ir_=np.where(kb)[0],np.where(kr)[0]
                for _ in range(200):
                    x=rng.choice(ib_,len(ib_)); y=rng.choice(ir_,len(ir_)); f=lambda A,z,ww:(A[z]*ww[z]).sum()/ww[z].sum(); o=np.ones(len(M)); boot.append((np.log(f(M,x,o)/f(M,y,w)),np.log(f(N,x,o)/f(N,y,w)),np.log((N[x].sum()/M[x].sum())/((N*w)[y].sum()/(M*w)[y].sum())),np.log(f(N,x,o)/f(N,y,wm))))
                bs=np.nanstd(np.where(np.isfinite(boot),boot,np.nan),0); Mb,Mr,Nb,Nr=av(M,kb),av(M,kr,w),av(N,kb),av(N,kr,w); pb,pr=kb[i],kr[i]; wp=w[i]
                print('%-17s %.1f-%.1f n %5d/%5d | M200 blue %.2f red %.2f ln %+.2f(%.2f) | N blue %.3f red %.3f ln %+.2f(%.2f) | N per M, blue over red ln %+.2f(%.2f) | N at the same M200 ln %+.2f(%.2f) | median log M %.2f/%.2f | rms speed over V200 %.2f/%.2f, inside 0.3 R200 %.2f/%.2f'%(lab,a,c_,kb.sum(),kr.sum(),Mb,Mr,np.log(Mb/Mr),bs[0],Nb,Nr,np.log(Nb/Nr),bs[1],np.log(Nb/Mb/(Nr/Mr)),bs[2],np.log(Nb/av(N,kr,wm)),bs[3],np.median(lM[kb]),np.median(lM[kr]),np.sqrt(np.mean(s1[pb]**2)) if pb.any() else np.nan,np.sqrt(np.average(s1[pr]**2,weights=wp[pr])),(rr[pb]<.3).mean() if pb.any() else np.nan,np.average(rr[pr]<.3,weights=wp[pr])))
