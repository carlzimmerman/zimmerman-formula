"""OCL3 second program, step 1: the sample. Prints counts only; no motion is looked at
(motions are copied to the star file unread). Run from the repository root with python3 -I."""
import os, numpy as np, pandas as pd, pyarrow.parquet as pq
K=4.74047
def old():
    rows=[l.rstrip('\n').split('\t') for l in open('real_research/data/oc_hunt2024_clusters.tsv') if l[0]!='#' and l.strip()]
    h=[x.strip() for x in rows[0]]
    d=pd.DataFrame([r for r in rows[3:] if len(r)==len(h)],columns=h).apply(lambda s:s.str.strip())
    for c in d.columns:
        if c not in('Name','Type','CMDCl50'): d[c]=pd.to_numeric(d[c],errors='coerce')
    return d
def key(s): return s.str.strip().str.lower().str.replace('_','').str.replace(' ','')
def sep(l1,b1,l2,b2):
    l1,b1,l2,b2=map(np.radians,(l1,b1,l2,b2))
    return 2*np.arcsin(np.sqrt(np.sin((b1-b2)/2)**2+np.cos(b1)*np.cos(b2)*np.sin((l1-l2)/2)**2))
def match():
    o=old(); n=pd.read_parquet('_external_data/ocl3/clusters.parquet')
    o['k']=key(o.Name); n['k']=key(n.name)
    assert o.k.is_unique
    print('duplicated new keys',n.k.duplicated().sum())
    m=o.merge(n,on='k',suffixes=('_o','_n')); print('names matched',len(m))
    m=m[(m.Type=='o')&(m.type=='o')&~m.split_cluster&~m.merged_cluster]; print('type o, whole',len(m))
    m['off_pc']=sep(m.GLON,m.GLAT,m.l,m.b)*m.dist50
    m=m[(m.off_pc<m.rJpc)&(abs(m.distance_50/m.dist50-1)<.2)&(m.MassJ>0)&(m.r50Jpc>0)&(m.rJpc>0)]; print('centre, distance, mass',len(m))
    f=[x[:-4] for x in os.listdir('real_research/data/opencluster_hr24/members') if x.endswith('.tsv')]
    seen=set(key(pd.Series(f))); print('older test names',len(seen),'found in 2024 table',o.k.isin(seen).sum())
    m['seen']=m.k.isin(seen); return m
if __name__=='__main__':
    m=match(); m['d']=m.distance_50/1000
    c=m[m.d<2]; print('nearer than 2 kpc',len(c),'small',(c.NJ<=250).sum())
    ids=set(c.id); cols=['id','ra','dec','probability','pmra','pmdec','pmra_error','pmdec_error','pmra_pmdec_corr','ruwe','astrometry_origin','unreliable_astrometry','phot_g_mean_mag','bp_rp','radial_velocity','radial_velocity_error','radial_velocity_origin']
    pf=pq.ParquetFile('_external_data/ocl3/members.parquet'); out=[]
    for i in range(pf.num_row_groups):
        t=pf.read_row_group(i,columns=cols).to_pandas(); out.append(t[t.id.isin(ids)])
    s=pd.concat(out).merge(c[['id','ra','dec','d','rJpc']].rename(columns={'ra':'ra0','dec':'dec0'}),on='id')
    a,d,a0,d0=[np.radians(s[x].values) for x in('ra','dec','ra0','dec0')]
    q=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a-a0)
    s['xt']=np.cos(d)*np.sin(a-a0)/q; s['yt']=(np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a-a0))/q
    s['Rpc']=np.hypot(s.xt,s.yt)*s.d*1000
    s['ev']=K*s.d*(s.pmra_error+s.pmdec_error)/2
    ins=s[s.Rpc<s.rJpc].copy()
    ins['clean']=(ins.astrometry_origin=='all_source_astrometry')&(ins.unreliable_astrometry==False)&(ins.ruwe<1.4)
    ins['good']=ins.clean&(ins.ev<.15)
    ok=ins[ins.good]; n=ok.groupby('id').size(); c=c.assign(ngood=c.id.map(n).fillna(0).astype(int))
    c['use']=c.ngood>=20
    # book-keeping for dropped members, by origin
    g=ins.groupby('id'); c['ntid']=c.id.map(g.size())
    small=c.NJ<=250
    for nm,q in(('FRESH small',~c.seen&small),('SEEN small',c.seen&small),('FRESH big',~c.seen&~small),('SEEN big',c.seen&~small)):
        x=c[q&c.use]; print(f'{nm:12s} clusters {len(x):4d} stars {x.ngood.sum():6d} median stars {x.ngood.median():.0f} dist {x.d.median():.2f} mass {x.MassJ.median():.0f} r50 {x.r50Jpc.median():.2f} logAge {x.logAge50.median():.2f}')
        y=ins[ins.id.isin(x.id)]; print('   origins inside tidal radius:',y.astrometry_origin.value_counts(normalize=True).round(4).to_dict())
        print('   share with p<0.5',round((ok[ok.id.isin(x.id)].probability<.5).mean(),3),' distance new/old median',round((x.distance_50/x.dist50).median(),4))
    c.drop(columns=['Name']).to_parquet('_external_data/ocl3b/clusters.parquet')
    ins[ins.id.isin(c.id[c.use])].to_parquet('_external_data/ocl3b/stars.parquet')
