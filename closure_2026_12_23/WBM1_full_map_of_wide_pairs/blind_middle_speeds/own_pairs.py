import sys,time; from lib import *
from scipy.spatial import cKDTree
t0=time.time(); d=np.load('REPO/real_research/data/widebinaries/dr4_extract/stage_A.npz')
S={k:d[k] for k in d.files}; f=(S['parallax']>3.9)&(S['phot_g_mean_mag']<19)&(np.abs(S['b'])>14)&(S['parallax']>5*S['parallax_error'])&np.isfinite(S['pmra_error'])
S={k:v[f] for k,v in S.items()}; n=len(S['ra']); print('stars G<19',n,time.time()-t0,flush=True)
xyz,e_,n_=unit(S['ra'],S['dec']); plx=S['parallax']; T=cKDTree(xyz)
good=(S['phot_g_mean_mag']<17)&(plx>4)&(plx>40*S['parallax_error'])&(S['ruwe']<1.4)&(S['ipd_frac_multi_peak']<=2)&(np.abs(S['b'])>15)&np.isfinite(S['bp_rp'])
print('good',good.sum())
G=np.where(good)[0]; TG=cKDTree(xyz[G])
def nb(tree,ids,cen,rAU):  # flat list of (i,j) inside rAU
    A=[];C=[]; r=rAU*1e-3*plx[ids]/206264.806; o=np.argsort(r); ids=ids[o];cen=cen[o];r=r[o]
    for a in range(0,len(ids),20000):
        L=tree.query_ball_point(cen[a:a+20000],2*np.sin(r[a:a+20000]/2)); c=np.array([len(x) for x in L]); A.append(np.repeat(ids[a:a+20000],c)); C.append(np.concatenate([np.array(x,int) for x in L]))
    return np.concatenate(A),np.concatenate(C)
def comov(i,j,vmax,nsig):
    e=np.hypot(S['parallax_error'][i],S['parallax_error'][j]); q=np.abs(plx[i]-plx[j])<nsig*e
    dd=np.abs(1/plx[i]-1/plx[j])*1e3; q&=dd<np.maximum(8,3*np.hypot(1e3*S['parallax_error'][i]/plx[i]**2,1e3*S['parallax_error'][j]/plx[j]**2))
    ee=np.sqrt(S['pmra_error'][i]**2+S['pmra_error'][j]**2+S['pmdec_error'][i]**2+S['pmdec_error'][j]**2)
    m=np.hypot(S['pmra'][i]-S['pmra'][j],S['pmdec'][i]-S['pmdec'][j]); return q&(K*m/plx[i]<vmax+2*K*ee/plx[i])
# company: G<19 stars within 60 kAU moving alike (third stars), and within 1 pc at 3 km/s (crowded places)
i,j=nb(T,G,xyz[G],6e4); q=(i!=j)&comov(i,j,2.0,4.); c60=np.bincount(i[q],minlength=n)
i,j=nb(T,G,xyz[G],206265.); q=(i!=j)&comov(i,j,3.0,3.); c1=np.bincount(i[q],minlength=n)
print('company done',time.time()-t0,np.bincount(np.minimum(c60[G],6)),np.percentile(c1[G],[50,90,99]),flush=True)
def pairs(cen,shifted):
    i,j=nb(TG,G,cen,3.3e4); j=G[j]
    q=(i!=j); i,j=i[q],j[q]
    if not shifted:
        br=S['phot_g_mean_mag'][i]<=S['phot_g_mean_mag'][j]; i,j=i[br],j[br]
    else:
        br=S['phot_g_mean_mag'][i]<=S['phot_g_mean_mag'][j]; i,j=i[br],j[br]   # each unordered pair also counted once
    q=comov(i,j,6.,3.)&(np.abs(1/plx[i]-1/plx[j])*1e3<8); i,j=i[q],j[q]
    if shifted: q=(c60[i]<=1)&(c60[j]<=1)
    else: q=(c60[i]==1)&(c60[j]==1)
    q&=(c1[i]<=4)&(c1[j]<=4); return i[q],j[q]
KEY=['ra','dec','parallax','parallax_error','pmra','pmdec','pmra_error','pmdec_error','pmra_pmdec_corr','phot_g_mean_mag','bp_rp','radial_velocity','radial_velocity_error']
O={k+'1':[] for k in KEY}|{k+'2':[] for k in KEY}|{'w':[]}
rng=default_rng(3)
def add(i,j,w,ra1=None,de1=None):
    for k in KEY: O[k+'1'].append(S[k][i]); O[k+'2'].append(S[k][j])
    if ra1 is not None: O['ra1'][-1]=ra1; O['dec1'][-1]=de1
    O['w'].append(np.full(len(i),w)); print(w,len(i),time.time()-t0,flush=True)
i,j=pairs(xyz[G],False); add(i,j,1.)
for t in range(8):
    sz=rng.uniform(1.5,3); pa=t*np.pi/4+rng.uniform(0,.3); r=np.radians(sz)
    c=xyz*np.cos(r)+np.sin(r)*(np.sin(pa)*e_+np.cos(pa)*n_); c/=np.linalg.norm(c,axis=1)[:,None]
    ra=np.degrees(np.arctan2(c[:,1],c[:,0]))%360; de=np.degrees(np.arcsin(np.clip(c[:,2],-1,1)))
    i,j=pairs(c[G],True); add(i,j,-1/8,ra[i],de[i])
np.savez('own_pairs.npz',**{k:np.concatenate(v) for k,v in O.items()})
