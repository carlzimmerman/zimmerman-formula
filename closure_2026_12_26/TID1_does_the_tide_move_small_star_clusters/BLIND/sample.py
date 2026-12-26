"""Build the sample. mode 'places': no proper motion of a star is opened."""
import numpy as np, pandas as pd, os, sys
ROOT=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../..')); EXT=ROOT+'/_external_data/tid1_blind'; O=ROOT+'/_external_data/ocl3/'
rows=[l.rstrip('\n').split('\t') for l in open(ROOT+'/real_research/data/oc_hunt2024_clusters.tsv') if not l.startswith('#') and l.strip()]
h=pd.DataFrame(rows[3:],columns=[c.strip() for c in rows[0]]); norm=lambda s:s.astype(str).str.strip().str.replace(' ','_').str.lower()
for c in('MassJ','r50Jpc','rJpc','NJ','logAge50','dist50','GLON','GLAT'): h[c]=pd.to_numeric(h[c].str.strip(),errors='coerce')
h['key']=norm(h.Name); h=h[h.Type.str.strip()=='o'].drop_duplicates('key')
c=pd.read_parquet(O+'clusters.parquet'); c['key']=norm(c.name); print('type o new',(c.type.astype(str).str.strip()=='o').sum())
c=c[(c.type.astype(str).str.strip()=='o')&~c.split_cluster.fillna(False).astype(bool)&~c.merged_cluster.fillna(False).astype(bool)]
j=c.merge(h[['key','MassJ','r50Jpc','rJpc','NJ','logAge50','dist50','GLON','GLAT']],on='key')
def sep(l1,b1,l2,b2):
    l1,b1,l2,b2=map(np.radians,(l1,b1,l2,b2)); return 2*np.arcsin(np.sqrt(np.sin((b1-b2)/2)**2+np.cos(b1)*np.cos(b2)*np.sin((l1-l2)/2)**2))
j=j[(sep(j.l,j.b,j.GLON,j.GLAT)*j.distance_50<j.rJpc)&(abs(np.log(j.distance_50/j.dist50))<.2)&np.isfinite(j.radial_velocity)&(j.MassJ>0)&(j.distance_50<3000)]
print('matched, under 3 kpc:',len(j))
cols=['id','source_id','probability','l','b','ra','dec','pmra_error','pmdec_error','pmra_pmdec_corr','ruwe','phot_g_mean_mag','astrometry_origin','unreliable_astrometry']
m=pd.read_parquet(O+'members.parquet',columns=cols); m=m[m.id.isin(j.id)&(m.astrometry_origin.astype(str)=='all_source_astrometry')&~m.unreliable_astrometry.fillna(True).astype(bool)&(m.ruwe<1.4)]
m=m.merge(j[['id','l','b','distance_50','rJpc']].rename(columns={'l':'lc','b':'bc'}),on='id')
m['err']=4.7405*m.distance_50/1e3*np.hypot(m.pmra_error,m.pmdec_error)/np.sqrt(2)
m=m[(sep(m.l,m.b,m.lc,m.bc)*m.distance_50<m.rJpc)&(m.err<.15)]
n=m.groupby('id').size(); j['nuse']=j.id.map(n).fillna(0).astype(int); j=j[j.nuse>=20].reset_index(drop=True); m=m[m.id.isin(j.id)]
j['main']=(j.logAge50>8)&(j.distance_50<2000); M=j[j.main]
print('with 20 stars',len(j),'MAIN',len(M),'median D %.0f mass %.0f age %.0f size %.3f stars %d'%(M.distance_50.median(),M.MassJ.median(),(10**(M.logAge50-6)).median(),(M.r50Jpc/M.rJpc).median(),M.nuse.median()))
k=np.sqrt(4.30091e-3*M.MassJ/M.rJpc**3)*1e3; print('sqrt(GM/rJ^3) km/s/kpc quartiles',np.percentile(k,[5,25,50,75,95]).round(1),'(model 40.8)')
print('mean star mass MassJ/NJ',np.median(M.MassJ/M.NJ).round(2)); print('rv stars',M.radial_velocity_n_stars.describe().to_dict())
keep=['name','id','l','b','ra','dec','distance_50','pmra','pmdec','radial_velocity','radial_velocity_error','radial_velocity_n_stars','MassJ','r50Jpc','rJpc','NJ','logAge50','nuse','main']
j[keep].to_pickle(EXT+'/cl.pkl'); m.drop(columns=['astrometry_origin','unreliable_astrometry','lc','bc','distance_50','rJpc']).to_pickle(EXT+'/st_places.pkl')
