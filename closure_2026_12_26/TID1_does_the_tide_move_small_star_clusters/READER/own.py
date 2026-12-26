# The independent reader's own program, as the reader left it but for the paths.
import os; ROOT_=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','..')
import sys,os,numpy as np,pandas as pd,pyarrow.parquet as pq
R=os.path.join(ROOT_,'')
sys.path[:0]=[R+'closure_2026_12_25/OCL3_star_clusters_with_gaia_dr4',R+'closure_2026_12_25/OCL1_do_star_clusters_follow_the_galaxy_law']
import ocl3_lib as L3
c,m=L3.load(motions=True)
q=pq.read_table(L3.BIG+'/clusters.parquet',columns=['id','pmra','pmdec','radial_velocity','radial_velocity_error','radial_velocity_n_stars']).to_pandas()
c=c.merge(q,on='id'); K=4.740470446
ok=(m.rho<m.RJ)&(m.astrometry_origin=='all_source_astrometry')&(~m.unreliable_astrometry.astype(bool))&(m.ruwe<1.4)&(m.e<.15)
m=m[ok]
# galactic pole, node from the standard definition (J2000)
r=np.radians; ag,dg,ln=r(192.85948),r(27.12825),r(122.93192)
def u(a,d): return np.array([np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)])
zg=u(ag,dg); ncp=np.array([0,0,1.]); p=ncp-(ncp@zg)*zg; p/=np.linalg.norm(p); w=np.cross(zg,p) # p has l=ln
xg=np.cos(ln)*p-np.sin(ln)*w; yg=np.sin(ln)*p+np.cos(ln)*w; T=np.array([xg,yg,zg])
out=[]
for i,g in m.groupby('id'):
    k=c[c.id==i].iloc[0]
    if len(g)<20 or not np.isfinite(k.radial_velocity) or k.distance_50>=2000 or k.age<=8: continue
    D=k.distance_50
    def tri(a,d):
        a,d=r(np.atleast_1d(a)),r(np.atleast_1d(d)); n=u(a,d).T; ea=np.stack([-np.sin(a),np.cos(a),0*a],1); ed=np.cross(n,ea); return n@T.T,ea@T.T,ed@T.T
    n0,ea,ed=tri(k.ra,k.dec); V=k.radial_velocity*n0[0]+K*D/1e3*(k.pmra*ea[0]+k.pmdec*ed[0]); n0=n0[0]
    n,ea,ed=tri(g.ra.values,g.dec.values); vt=K*D/1e3*(g.pmra.values[:,None]*ea+g.pmdec.values[:,None]*ed)
    res=vt-(V-(n@V)[:,None]*n)
    el=np.cross([0,0,1.],n0); el/=np.linalg.norm(el); eb=np.cross(n0,el)
    s=D*np.stack([n@el,n@eb],1)/(n@n0)[:,None]
    # local l,b directions of each star
    L=np.cross([0,0,1.],n); L/=np.linalg.norm(L,axis=1)[:,None]; B=np.cross(n,L)
    y=np.stack([(res*L).sum(1),(res*B).sum(1)],1); er=K*D/1e3*np.sqrt((g.pmra_error.values**2+g.pmdec_error.values**2)/2)
    # trimmed: iterative 2.5 sigma clip, weighted least squares
    o=[]
    for j in (0,1):
        yy=y[:,j]; keep=abs(yy-np.median(yy))<1.5; X=np.c_[np.ones(len(s)),s]
        for _ in range(15):
            sg=max(1.4826*np.median(abs(yy[keep]-np.median(yy[keep]))),.05) if _==0 else max(1.4826*np.median(abs(d[keep])),.05)
            wt=1/(max(sg**2-np.median(er)**2,.02**2)+er**2); W=wt*keep; C=np.linalg.inv((X*W[:,None]).T@X); b=C@((X*W[:,None]).T@yy); d=yy-X@b; k2=abs(d)<2.5*sg*1.0
            if (k2==keep).all(): break
            keep=k2
        o+= [b[1+j],np.sqrt(C[1+j,1+j])*1.05,b[2-j]]
    P=D*n0-np.array([8178.,0,0]); a=np.array([P[0],P[1],0]); a/=np.linalg.norm(a); t=np.array([a[1],-a[0],0])
    f=np.arctan2(el@t,el@a); out.append([i,len(g),D,k.l,k.b,k.M,k.R,k.RJ,k.NJ,k.age,k.seen,k.radial_velocity,k.radial_velocity_error,f,*o,V@el,V@eb,n0@a,el@a,eb@a,n0@t,el@t,V@n0,k.ra,k.dec])
import pickle; pickle.dump(out,open('own.pkl','wb')); print(len(out))
