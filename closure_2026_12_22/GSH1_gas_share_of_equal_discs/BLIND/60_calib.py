from core import *
from scipy.spatial import cKDTree
def xyz(ra,dec):
    r,d=np.radians(ra),np.radians(dec); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
s=pd.read_pickle('sga.pkl'); f=pd.read_pickle('fashi.pkl'); A=pd.read_pickle('apertif.pkl'); S=pd.read_pickle('sparc.pkl')
s=s[(s.g_mag_sb26>0)&(s.r_mag_sb26>0)].reset_index(drop=True)
nm={str(k).strip().upper().replace(' ',''):i for i,k in enumerate(s.galaxy)}
def key(k):
    k=k.upper()
    for p in('NGC','UGCA','UGC','IC','DDO'):
        if k.startswith(p) and k[len(p):].isdigit(): return [p+k[len(p):], p+k[len(p):].zfill(4), p+k[len(p):].zfill(5), p+k[len(p):].zfill(3),p+str(int(k[len(p):]))]
    return [k]
S['ra']=np.nan;S['dec']=np.nan;S['inop']=np.nan;S['cz']=np.nan;S['ms_at']=np.nan;S['gr']=np.nan
q0=.2; inc=np.degrees(np.arccos(np.sqrt(np.clip((s.ba**2-q0**2)/(1-q0**2),0,1)))).values
g0=s.g_mag_sb26-3.214*s.ebv; r0=s.r_mag_sb26-2.165*s.ebv; gr=(g0-r0).values; lr=(3.4215195257945465+(22.5-r0)/2.5+.7547362145700331*(gr-.6)).values
for i,g in S.iterrows():
    for k in key(g['name']):
        if k in nm: j=nm[k]; S.loc[i,['ra','dec','inop','cz','ms_at','gr']]=[s.ra[j],s.dec[j],inc[j],s.z_leda[j]*299792.458,lr[j]+2*np.log10(g.D)-.30103,gr[j]]; break
t=S[S.ra.notna()]; print('SPARC in atlas',len(t),'atlas minus 3.6um star mass: median %.3f sd %.3f'%(np.median(t.ms_at-t.ms),1.4826*np.median(np.abs(t.ms_at-t.ms-np.median(t.ms_at-t.ms)))))
xx=t.mg-t.ms-usual(np.clip(np.log10(10**t.ms+10**t.mg),8,None)); dd=(t.ms_at-t.ms).values; ok=np.abs(dd)<.5
b=huber(np.c_[np.ones(ok.sum()),xx.values[ok]],dd[ok])[0]; print(' slope of (atlas - 3.6um) star mass on gas share: %.3f'%b[1], 'on colour',huber(np.c_[np.ones(ok.sum()),t.gr.values[ok]],dd[ok])[0][1])
F=f; T=cKDTree(xyz(F.ra,F.dec)); out=[]
for d in(S[S.ra.notna()],A):
    for _,g in d.iterrows():
        p=xyz(np.array([g.ra]),np.array([g.dec]))[0]; l=np.array(T.query_ball_point(p,np.radians(2/60.)),int)
        if len(l)==0: continue
        l=l[np.abs(F.v_opt.values[l]-g.cz)<150]
        if len(l)==0: continue
        dd=((T.data[l]-p)**2).sum(1); k=l[np.argmin(dd)]
        out.append({**g.to_dict(),'fid':F.fashi_id[k],'W50':F.W_50[k],'W20':F.W_20[k],'eW':F.W_50_err[k],'snr':F.snr[k],'fm':F.mass[k],'fD':F.distance[k]})
C=pd.DataFrame(out); C['used']=C.fid.isin(set(W['used'])); print('matched',len(C),C.groupby('set').size().to_dict(),'in the used list',C.used.sum())
C['mt']=np.log10(10**C.ms+10**C.mg); C['x']=C.mg-C.ms-usual(np.clip(C.mt,8,None)); C.to_pickle('calib.pkl')
def fit(d,inccol,tx,lab,mass=False):
    X=np.log10(d.W50/(2*np.sin(np.radians(d[inccol]))))-L150; Y=np.log10(d.v)-L150
    # speed scaled if tilt differs: V from gas tilt
    A_=np.c_[np.ones(len(X)),X,d.x]
    if mass: A_=np.c_[A_,d.mt-10]
    b,r,w,sc=huber(A_,Y.values); rg=np.random.default_rng(1); o=[]
    for _ in range(300):
        i=rg.integers(0,len(X),len(X)); o.append(huber(A_[i],Y.values[i],it=15)[0])
    e=np.std(o,0); print('  %-46s n %3d level %.3f slope %.3f lean %.4f +- %.4f scatter %.3f'%(lab,len(X),b[0],b[1],b[2],e[2],sc))
U=C[(C.inc>=40)&(C.inc<=80)&(C.eW<.1*C.W50)&(C.snr>10)]
fit(U,'inc',0,'gas tilt in both')
fit(U[U.set=='S'],'inc',0,'SPARC'); fit(U[U.set=='A'],'inc',0,'Apertif')
u2=U[(U.inop>=45)&(U.inop<=80)]; fit(u2,'inop',0,'ATLAS tilt for the width, gas tilt for speed'); fit(u2,'inc',0,'same galaxies, gas tilt')
u3=u2[np.abs(u2.inop-u2.inc)<=10]; fit(u3,'inop',0,'same, tilts within 10 deg')
for a,b_ in((9,10.25),(10.25,11.5)): fit(U[(U.mt>a)&(U.mt<b_)],'inc',0,'mass %.2f-%.2f'%(a,b_)); fit(u2[(u2.mt>a)&(u2.mt<b_)],'inop',0,'  atlas tilt, mass %.2f-%.2f'%(a,b_))
fit(U,'inc',0,'gas tilt, mass as extra',mass=True); fit(u2,'inop',0,'atlas tilt, mass as extra',mass=True)
z=u2; di=np.log10(np.sin(np.radians(z.inop))/np.sin(np.radians(z.inc))); k=np.abs(di)<.12; b=huber(np.c_[np.ones(k.sum()),z.x[k],z.mt[k]-10],di[k].values)[0]; print('log sin(atlas)/sin(gas): median %.4f, on gas share %.4f, on mass %.4f, n %d'%(np.median(di),b[1],b[2],k.sum()))
print('calibrators: spread of x %.2f, mean x %.2f; distance median %.0f; dist range'%(C.x.std(),C.x.median(),C.D.median()),np.percentile(C.D,[10,90]))
