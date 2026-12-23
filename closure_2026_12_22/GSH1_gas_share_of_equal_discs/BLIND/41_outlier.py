from core import *
A=pd.read_pickle('apertif.pkl'); S=pd.read_pickle('sparc.pkl'); s=pd.read_pickle('sga.pkl')
g=A[A.name.str.contains('021623.5')].iloc[0]; print(g.to_dict())
d=np.hypot((s.ra-g.ra)*np.cos(np.radians(g.dec)),s.dec-g.dec)*60; k=d<5
t=s[k].assign(sep=d[k]).sort_values('sep'); t['mag_g_tot']=22.5-2.5*np.log10(t.flux_g.clip(1e-9)); t['mag_r_tot']=22.5-2.5*np.log10(t.flux_r.clip(1e-9)); t['cz']=t.z_leda*299792.458
print(t[['sga_id','galaxy','sep','cz','ba','d26','sma_sb26','r_sma50','g_mag_sb26','r_mag_sb26','z_mag_sb26','mag_g_tot','mag_r_tot','flux_w1','ebv','morphtype','type','ref_cat','group_mult']].T.to_string())
for nme,D in(('A',A),('S',S)):
    x=D.mg-D.ms-usual(np.clip(np.log10(10**D.ms+10**D.mg),8,None)); print(nme,'x range sorted ends',np.round(np.sort(x)[:4],2),np.round(np.sort(x)[-4:],2))
gr=(s.g_mag_sb26-s.r_mag_sb26-1.049*s.ebv); ok=(s.g_mag_sb26>0)&(s.r_mag_sb26>0)
dr=s.r_mag_sb26-(22.5-2.5*np.log10(s.flux_r.clip(1e-9))); print('atlas: with g,r light',ok.sum(),' g-r outside -0.3..1.5:',(ok&((gr<-.3)|(gr>1.5))).sum(),' isophotal and total r differ by >1 mag:',(ok&(dr.abs()>1)).sum())
n=load(); m=main_cut(n); a=n[m]; x=a.mg-a.ms-usual(a.mt); r_tot=22.5-2.5*np.log10(s.flux_r.clip(1e-9)).values[a.j]; g_tot=22.5-2.5*np.log10(s.flux_g.clip(1e-9)).values[a.j]
da=a.s_r_mag_sb26.values-r_tot; dt=(a.s_lr-a.s_lr_tot).values
b1=(a.s_gr<-.3)|(a.s_gr>1.5); b2=np.abs(da)>1; b3=np.abs(dt)>.4
print('main sample',len(a),'colour outside -0.3..1.5:',b1.sum(),' r differs >1 mag:',b2.sum(),' star light differs >0.4 dex:',b3.sum(),' |x|>1.5:',(np.abs(x)>1.5).sum(),' |x|>0.8:',(np.abs(x)>.8).sum(),'both b3 and |x|>.8',(b3&(np.abs(x)>.8)).sum(),'x min max',x.min(),x.max())
print(a.assign(x=x,da=da,dt=dt)[np.abs(x)>1.5][['s_galaxy','x','ms','mg','s_gr','da','dt','knownz','sep']].to_string())
sam=Sample(a.ms,a.mg,np.hypot(a.mass_err,.05),a.W_50,a.s_inc,pool_ms=n.ms.values[~n.nb],pool_mg=n.mg.values[~n.nb])
for ft in A0:
    b,mt,xx,y,A_,bb,r,sc=sam.beta('law',ft,full=True)
    for lab,q in(('all',np.ones(len(a),bool)),('bad light out (colour or r or star light)',~(b1|b2|b3).values),('|x|<1.5',np.abs(xx)<1.5)): print(ft,'main',lab,q.sum(),'%.4f'%huber(design(mt[q],xx[q])[0],y[q])[0][-1])
