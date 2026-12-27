"""Build the sample from the raw lists. Writes three files: clusters; stars with distance from the middle and
brightness only (open.pkl); and the places on the sky themselves (sealed.pkl), which only read.py may open.
Nothing about direction is printed here."""
import numpy as np, pandas as pd, os
H=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.abspath(H+'/../../..'); EXT=ROOT+'/_external_data/tid2_blind'; O=ROOT+'/_external_data/ocl3/'
rows=[l.rstrip('\n').split('\t') for l in open(ROOT+'/real_research/data/oc_hunt2024_clusters.tsv') if not l.startswith('#') and l.strip()]
h=pd.DataFrame(rows[3:],columns=[c.strip() for c in rows[0]])
norm=lambda s:s.astype(str).str.strip().str.replace(' ','_').str.lower()
num=['MassJ','e_MassJ','r50Jpc','rJpc','NJ','logAge50','AV50','dist50','GLON','GLAT']
for c in num: h[c]=pd.to_numeric(h[c].str.strip(),errors='coerce')
h['key']=norm(h.Name); h=h[h.Type.str.strip()=='o'].drop_duplicates('key')
c=pd.read_parquet(O+'clusters.parquet'); c['key']=norm(c.name)
c=c[(c.type.astype(str).str.strip()=='o')&~c.split_cluster.fillna(False).astype(bool)&~c.merged_cluster.fillna(False).astype(bool)]
j=c.merge(h[['key']+num],on='key'); print('joined',len(j))
j=j[(abs(j.distance_50/j.dist50-1)<.2)&(j.MassJ>0)&(j.rJpc>0)&(j.logAge50>8)]; print('distance alike, older than 100 Myr',len(j))
m=pd.read_parquet(O+'members.parquet',columns=['id','l','b','probability','phot_g_mean_mag','bp_rp','ruwe']); m=m[m.id.isin(j.id)]
q=j.set_index('id').loc[m.id.values]
rad=np.radians; l,b,lc,bc=rad(m.l.values),rad(m.b.values),rad(q.l.values),rad(q.b.values)
den=np.sin(bc)*np.sin(b)+np.cos(bc)*np.cos(b)*np.cos(l-lc)
D=q.distance_50.values/q.rJpc.values
m['X']=np.cos(b)*np.sin(l-lc)/den*D; m['Y']=(np.cos(bc)*np.sin(b)-np.sin(bc)*np.cos(b)*np.cos(l-lc))/den*D     # units of listed tidal radius
m['ang']=den>.5; m=m[m.ang]
m=m[np.hypot(m.X,m.Y)<1.]                                       # inside, about the listed middle
for k in range(3):                                               # then about the median place
    g=m.groupby('id'); m['x']=m.X-g.X.transform('median'); m['y']=m.Y-g.Y.transform('median'); m=m[np.hypot(m.x,m.y)<1.]
m['r']=np.hypot(m.x,m.y); n=m.groupby('id').size(); j['n']=j.id.map(n).fillna(0).astype(int); j=j[j.n>=20].reset_index(drop=True)
m=m[m.id.isin(j.id)].reset_index(drop=True)
nv=set(int(s) for s in open(H+'/../NOT_VOTING.txt').read().split()); j['vote']=~j.id.isin(nv)
print('clusters',len(j),'vote',j.vote.sum(),'seen before',(~j.vote).sum(),'of',len(nv))
g=m.groupby('id'); j['rh']=j.id.map(g.r.median()); j['Gfaint']=j.id.map(g.phot_g_mean_mag.quantile(.85))
b0,l0=rad(j.b),rad(j.l); d=j.distance_50/1e3; X=8.178-d*np.cos(b0)*np.cos(l0); Yg=d*np.cos(b0)*np.sin(l0)
j['R']=np.hypot(X,Yg); j['z']=(d*np.sin(b0)*1e3+20)
keep=['name','id','vote','l','b','distance_50','MassJ','e_MassJ','r50Jpc','rJpc','NJ','logAge50','AV50','n','rh','Gfaint','R','z']
j[keep].to_pickle(EXT+'/cl.pkl'); m[['id','r','probability','phot_g_mean_mag','bp_rp','ruwe']].to_pickle(EXT+'/open.pkl'); m[['id','x','y']].to_pickle(EXT+'/sealed.pkl')
v=j[j.vote]; print(v[['distance_50','MassJ','rJpc','logAge50','n','rh','Gfaint','AV50','R','z']].describe(percentiles=[.05,.16,.5,.84,.95]).round(3).to_string())
om=229./v.R; f=4.30091e-3*v.MassJ/v.rJpc**3*1e6/(2*om**2); print('GM/rJ^3 over 2 Omega^2 (V=229 flat): quantiles',np.percentile(f,[5,25,50,75,95]).round(2)); print('MassJ/NJ',np.median(v.MassJ/v.NJ).round(2),'r50J/rJ',np.median(v.r50Jpc/v.rJpc).round(3))
