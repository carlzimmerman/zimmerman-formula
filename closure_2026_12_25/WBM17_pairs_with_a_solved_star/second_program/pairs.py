"""Step 1. The pair list from the star tables. Prints counts only; real relative motions go to
a separate file (motions.npz) that is opened by read.py alone."""
from common import *
ORD='--ordinary' in sys.argv   # shown only: the old pairs, both stars clean, to G 17, error below 0.10
S=WB+'/dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract/'
z=np.load(S+'stage_A.npz'); sid=z['source_id']; order=np.argsort(sid); ss=sid[order]
def look(ids):
    j=np.clip(np.searchsorted(ss,ids),0,len(ss)-1); return order[j], ss[j]==ids
near=np.load(WB+'/dr4_extract/stage_F.npz'); nid=np.load(WB+'/dr4_extract/stage_A.npz')['source_id']
Rn=near['R']; ga,oa=look(nid[near['a']]); gb,ob=look(nid[near['b']])
print('near list',len(Rn),'both stars in the big table',(oa&ob).sum())
ok=oa&ob
far=np.load(WB+'/dr4cs1_shell/stage_F/stage_F.npz')
a=np.r_[ga[ok],far['a']]; b=np.r_[gb[ok],far['b']]; th=np.r_[near['th'][ok],far['th']]; R=np.r_[Rn[ok],far['R']]
which=np.r_[np.zeros(ok.sum(),int),np.ones(len(far['a']),int)]
print('far list',len(far['a']))
lo=np.minimum(sid[a],sid[b]); hi=np.maximum(sid[a],sid[b])
o=np.lexsort((which,hi,lo)); dup=np.r_[False,(lo[o][1:]==lo[o][:-1])&(hi[o][1:]==hi[o][:-1])]
keep=np.sort(o[~dup]); a,b,th,R,which=[q[keep] for q in (a,b,th,R,which)]
print('together, doubles out',len(a))
# --- stars' lists
oz=dict(np.load(BIG+'/orbits.npz')); T=list(oz['types']); os_=oz['sid']; ti=oz['ti']; P=oz['period']
W=WB+'/dr4cs1_shell/w2/rows/'
def ids(n):
    d=np.load(W+n+'.npz'); return d['source_id'][d['source_id_valid']]
acc=np.concatenate([ids(n) for n in ('nss_acceleration_astro','nss_acceleration_astro_supp','nss_non_linear_spectro','nss_multiple_orbits','nss_multiple_orbits_supp','nss_vim_fl')])
other=np.concatenate([ids(n) for n in ('nss_two_body_orbit','nss_two_body_orbit_supp','rvs_two_body_orbit','bh_two_body_orbit')])
use=np.unique(np.r_[a,b]); u=sid[use]
isacc=np.isin(u,acc); isorb=np.isin(u,other)|np.isin(u,os_)
inuse=np.isin(os_,u); os_,ti,P=os_[inuse],ti[inuse],P[inuse]
pos=np.searchsorted(u[np.argsort(u)],os_); su=np.argsort(u); k=su[pos]
n=len(u); Pmax=np.zeros(n); np.maximum.at(Pmax,k,P); 
astro=np.isin(ti,[T.index('Orbital'),T.index('AstroSpectroSB1')])
Pas=np.zeros(n); np.maximum.at(Pas,k[astro],P[astro]); nast=np.bincount(k[astro],minlength=n)
hasP=np.bincount(k,minlength=n)>0
def col(c): return z[c][use]
ruwe=col('ruwe')
kind1=(nast>0)&~np.isfinite(ruwe)&~isacc
kind2=~kind1&hasP&(Pmax<100)&(ruwe<1.4)&~isacc
clean=(ruwe<1.4)&~isacc&~isorb
print('stars in candidate pairs',n,'kind 1',kind1.sum(),'kind 2',kind2.sum(),'clean',clean.sum(),
      '| Orbital/AstroSpectroSB1 with a RUWE',((nast>0)&np.isfinite(ruwe)).sum())
code=np.where(kind1,1,np.where(kind2,2,np.where(clean,0,-1)))
Per=np.where(kind1,Pas,np.where(kind2,Pmax,np.nan))
loc=lambda i:np.searchsorted(use,i)
ia,ib=loc(a),loc(b); ca,cb=code[ia],code[ib]
m=((ca==0)&(cb==0)) if ORD else (ca>=0)&(cb>=0)&(ca+cb>0)
print('both clean' if ORD else 'one star solved, other clean or solved',m.sum())
a,b,th,R,which,ia,ib,ca,cb=[q[m] for q in (a,b,th,R,which,ia,ib,ca,cb)]
c={n:col(n).astype(float) for n in ('ra','dec','parallax','parallax_error','pmra','pmdec','pmra_error','pmdec_error','pmra_pmdec_corr','phot_g_mean_mag','bp_rp','ipd_frac_multi_peak','radial_velocity','radial_velocity_error','b')}
av=np.load(S+'AV_sfd98.npz')['av'][use]
G=lambda n:(c[n][ia],c[n][ib])
p1,p2=G('parallax'); e1,e2=G('parallax_error'); g1,g2=G('phot_g_mean_mag'); mp1,mp2=G('ipd_frac_multi_peak')
OFF=0.060                                    # Gaia's own correction, median -0.060 mas (WBJ1's rules, section 2)
w1,w2=e1**-2,e2**-2; pm_=(p1*w1+p2*w2)/(w1+w2); plx=pm_+OFF; sp=(w1+w2)**-.5; d=1000/plx
d1,d2=1000/(p1+OFF),1000/(p2+OFF); sd=np.hypot(d1**2*e1/1000,d2**2*e2/1000)
sep=th*d/1000                                 # kAU
MG1=g1-5*np.log10(d/10); MG2=g2-5*np.log10(d/10)
m1=mass_of_MG(MG1)*np.where(ca>0,1.35,1); m2=mass_of_MG(MG2)*np.where(cb>0,1.35,1); M=m1+m2
vc=np.sqrt(GMS*M/(sep*KAU))/1000             # km/s
xa,xb=G('pmra_error'); ya,yb=G('pmdec_error')
svx=np.sqrt((xa**2+xb**2+ya**2+yb**2)/2)*K*d/1000/vc
steps=[('|b| > 15 deg',(abs(G('b')[0])>15)&(abs(G('b')[1])>15)),
 ('distance under 500 pc',d<500),
 ('parallax to 1 in 40',(p1/e1>=40)&(p2/e2>=40)),
 ('two-peaked at most 2',(mp1<=2)&(mp2<=2)),
 ('distances agree, min(4 err, 8 pc)',abs(d1-d2)<np.minimum(4*sd,8)),
 ('dust below 0.5',(av[ia]<.5)&(av[ib]<.5)),
 ('G to 18.5 (17 for the old pairs)',np.maximum(g1,g2)<(17 if ORD else 18.5)),
 ('mass 0.464 to 4.31',(M>.464)&(M<4.31)),
 ('separation 0.3 to 30 kAU',(sep>.3)&(sep<30))]
s=np.ones(len(a),bool)
for n_,q in steps: s&=q; print('%-36s %7d'%(n_,s.sum()))
closep=s&(sep<2)&(svx<.15); mainp=s&(sep>=2)&(R<.01)
print('2 to 30 kAU and chance below 0.01:',mainp.sum(),'; error below 0.15:',(mainp&(svx<.15)).sum())
mainp&=svx<(.10 if ORD else .15)
if ORD: closep&=False
y=GMS*M/(sep*KAU)**2
def cnt(q,t): print('%-26s all %5d | near %5d far %5d | below a0 canonical %4d (near %d far %d) alt %4d'%(t,q.sum(),(q&(d<250)).sum(),(q&(d>=250)).sum(),(q&(y<A0['canonical'])).sum(),(q&(y<A0['canonical'])&(d<250)).sum(),(q&(y<A0['canonical'])&(d>=250)).sum(),(q&(y<A0['alt'])).sum()))
cnt(mainp,'main'); cnt(mainp&(np.maximum(g1,g2)<17),'both to G 17')
absdiff4=abs(d1-d2)<4*sd
deg=np.bincount(np.r_[a[mainp],b[mainp]]); print('stars in two main pairs',(deg>1).sum())
print('kinds (a,b):',{(i,j):int((mainp&(ca==i)&(cb==j)).sum()) for i in range(3) for j in range(3)})
print('close pairs 0.3 to 2 kAU, chance number known below 0.01:',(closep&(R<.01)).sum(),'any:',closep.sum(),'without chance number',(closep&~np.isfinite(R)).sum())
if '--save' in sys.argv:
    q=mainp|closep; I=lambda x:x[q]
    r1,r2=np.radians(G('ra')[0]),np.radians(G('ra')[1]); D1,D2=np.radians(G('dec')[0]),np.radians(G('dec')[1])
    def tri(ra,de):
        l=np.stack([np.cos(de)*np.cos(ra),np.cos(de)*np.sin(ra),np.sin(de)],1)
        E=np.stack([-np.sin(ra),np.cos(ra),0*ra],1); N=np.stack([-np.sin(de)*np.cos(ra),-np.sin(de)*np.sin(ra),np.cos(de)],1); return l,E,N
    l1,E1,N1=tri(r1,D1); l2,E2,N2=tri(r2,D2); l0=l1+l2; l0/=np.linalg.norm(l0,axis=1)[:,None]
    E0=np.stack([-l0[:,1],l0[:,0],0*l0[:,0]],1); E0/=np.linalg.norm(E0,axis=1)[:,None]; N0=np.cross(l0,E0)
    ma1,ma2=G('pmra'); md1,md2=G('pmdec'); f=K*d/1000
    dot=lambda x,y:(x*y).sum(1)
    t1=ma1[:,None]*E1+md1[:,None]*N1; t2=ma2[:,None]*E2+md2[:,None]*N2      # mas/yr, in space
    rv1,rv2=G('radial_velocity'); re1,re2=G('radial_velocity_error')
    # a solved star's radial speed swings with its orbit: used only if no other is there
    wr1=np.where(np.isfinite(rv1),1/(re1**2+1+np.where(ca>0,100,0)),0); wr2=np.where(np.isfinite(rv2),1/(re2**2+1+np.where(cb>0,100,0)),0)
    hr=(wr1+wr2)>0; rv=np.where(hr,(np.nan_to_num(rv1)*wr1+np.nan_to_num(rv2)*wr2)/np.where(hr,wr1+wr2,1),0)
    V=(t1+t2)/2+(rv/f)[:,None]*l0                                            # common motion, mas/yr
    per=np.stack([dot(V,E1)-dot(V,E2),dot(V,N1)-dot(V,N2)],1)               # what the common motion alone gives to star a minus star b
    c1=V-dot(V,l1)[:,None]*l1; c2=V-dot(V,l2)[:,None]*l2
    rel=(t1-c1)-(t2-c2); relE,relN=dot(rel,E0),dot(rel,N0)
    dx=l1-l2; ux,uy=dot(dx,E0),dot(dx,N0); ur=np.hypot(ux,uy)
    common=np.stack([dot(V,E0),dot(V,N0)],1)
    ea1,ea2=G('pmra_error'); ed1,ed2=G('pmdec_error'); co1,co2=G('pmra_pmdec_corr')
    np.savez(BIG+('/pairs_ord.npz' if ORD else '/pairs.npz'),sid_a=sid[a[q]],sid_b=sid[b[q]],ca=I(ca),cb=I(cb),Pa=Per[ia][q],Pb=Per[ib][q],th=I(th),plx=I(plx),splx=I(sp),plxraw=I(np.where(g1<=g2,p1,p2)),d=I(d),sep=I(sep),
      m1=I(m1),m2=I(m2),M=I(M),vc=I(vc),err=I(svx),g1=I(g1),g2=I(g2),R=I(R),main=mainp[q],close=closep[q],per=per[q],common=common[q],hasrv=I(hr),
      u=np.stack([ux/ur,uy/ur],1)[q],ang=ur[q],cov=np.stack([ea1**2,ed1**2,co1*ea1*ed1,ea2**2,ed2**2,co2*ea2*ed2],1)[q],chi=I((d1-d2)/sd))
    np.savez(BIG+('/motions_ord.npz' if ORD else '/motions.npz'),sid_a=sid[a[q]],rel=np.stack([relE,relN],1)[q],raw=np.stack([ma1-ma2,md1-md2],1)[q])
    print('saved',q.sum(),'share with a radial speed %.3f'%hr[mainp].mean(),'scatter of distance difference over its error, main %.3f'%np.std(((d1-d2)/sd)[mainp]))
