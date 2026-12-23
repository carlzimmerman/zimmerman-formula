import pandas as pd, numpy as np, re, os
if not os.path.exists('sga.pkl'):
    s=pd.read_csv('REPO/_external_data/dtf1_desi_tf/sga.csv',usecols=['sga_id','galaxy','ra','dec','ba','d26','g_mag_sb26','r_mag_sb26','z_leda','ebv','flux_g','flux_r','morphtype','group_mult','group_primary'])
    s.to_pickle('sga.pkl')
s=pd.read_pickle('sga.pkl'); print(len(s)); print(s.describe().T.to_string())
rows=[]
for l in open('../given/SPARC_Lelli2016c.mrt').read().split('\n')[98:]:
    if len(l)<90: continue
    p=l.split()
    try: rows.append((p[0],float(p[2]),float(p[7]),float(p[13])))
    except Exception as e: print(l[:60],e)
sp=pd.DataFrame(rows,columns=['name','D','L','MHI']); print(len(sp))
def norm(n):
    n=n.upper().replace(' ','')
    m=re.match(r'^(NGC|UGC|IC|DDO|ESO|UGCA|PGC)0*(\d.*)$',n)
    if m: 
        r=m.group(2)
        if m.group(1)=='ESO': r='-'.join([x.lstrip('0') for x in re.split('-G?|G',r) if x])
        return m.group(1)+r
    return n
s['nn']=s.galaxy.map(norm); sp['nn']=sp.name.map(norm)
m=sp.merge(s,on='nn'); print('matched',len(m))
m=m[(m.flux_g>0)&(m.flux_r>0)]
for lab,ce in [('raw',0),('dered',1)]:
    Ag=3.214*m.ebv*ce; Ar=2.165*m.ebv*ce
    g=22.5-2.5*np.log10(m.flux_g)-Ag; r=22.5-2.5*np.log10(m.flux_r)-Ar
    for lab2,gr,fr in [('flux',g-r,np.log10(m.flux_r)+0.4*Ar),('sb26',m.g_mag_sb26-m.r_mag_sb26-Ag+Ar,(22.5-m.r_mag_sb26+Ar)/2.5)]:
        y=np.log10(m.L*1e9/m.D**2)-fr; x=gr-0.6
        k=np.isfinite(x)&np.isfinite(y)&(m.r_mag_sb26>0)&(m.g_mag_sb26>0) if lab2=='sb26' else np.isfinite(x)&np.isfinite(y)
        n0=k.sum()
        for it in range(20):
            c=np.polyfit(x[k],y[k],1); res=y-np.polyval(c,x); sd=res[k].std(ddof=2); k2=np.isfinite(res)&(abs(res)<3*sd)
            if (k2==k).all(): break
            k=k2
        print(lab,lab2,'c0 %.3f c1 %.3f sc %.3f'%(c[1],c[0],sd),k.sum(),n0)
