"""Blind check: N and A in mass bins, WIDE and DESI; cross shear and random signal."""
import sys,json
from stacklib import *
from scipy.stats import chi2
E=[10.6,10.9,11.1,11.3,11.5,11.7,12.2]
res={}
def table(name,s,m,base,edges=E,**kw):
    print('\n==',name); rows=[]
    for a,b in zip(edges[:-1],edges[1:]):
        q=base&np.isfinite(m)&(np.nan_to_num(m)>=a)&(np.nan_to_num(m)<b)
        if q.sum()<30: print(a,b,'n',(q&s.meas).sum(),'too few'); continue
        st=s.stack(q,m=m,**kw); r=RING
        row=dict(lo=a,hi=b,n=st.n,mean_m=st.mm,z=st.z,ds=st.ds[r].tolist(),err=st.err[r].tolist(),shape=st.shape[r].tolist(),boost=st.boost[r].tolist(),p_cross=float(chi2.sf(st.chi_cross(),3)),p_rand=float(chi2.sf(st.chi_rand(),3)),rand=st.rd[r].tolist(),outer=st.ds[4:].tolist(),outer_err=st.err[4:].tolist())
        print('%.2f-%.2f n %6d <m> %.3f z %.3f | DS %s +- %s (shape %s) boost %s | p cross %.2f rand %.2f'%(a,b,st.n,st.mm,st.z,np.round(st.ds[r],1),np.round(st.err[r],1),np.round(st.shape[r],1),np.round(st.boost[r],3),row['p_cross'],row['p_rand']))
        for f in('can','alt'):
            v=st.N(f+'_1000'); A=st.A(f+'_1000'); w='OFF' if v['lo_w']>4 else 'BELOW' if v['hi_w']<1 else 'ON' if v['hi_w']<=4 else 'CANNOT TELL'
            row[f]=dict(v,A=A[0],eA=A[1],chi2A=A[2],word=w); print('    %s N %.2f [%.2f,%.2f] widened [%.2f,%.2f] chi2 %.1f/2 | A %.2f +- %.2f chi2 %.1f/2 | %s | law at N=1 %s'%(f,v['N'],v['lo'],v['hi'],v['lo_w'],v['hi_w'],v['chi2'],A[0],A[1],A[2],w,np.round(st.model(0,f+'_1000')[r],1)))
        rows.append(row)
    res[name]=rows
if __name__=='__main__':
    W=Sample('W'); T=W.T; ok=np.isfinite(T['med'])
    table('WIDE',W,T['med'],ok)
    table('WIDE no boost',W,T['med'],ok,boost=False)
    table('WIDE north',W,T['med'],ok&~T['south']); table('WIDE south',W,T['med'],ok&T['south'])
    table('WIDE masked galaxies count as neighbours',W,T['med'],ok&(T['best_all']>0))
    table('LOST lenses: MASS_MED missing, binned on MASS_BEST',W,T['mbest'],~ok)
    S=Sample('S'); Q=S.T; ok=np.isfinite(Q['med'])&(Q['md']>5); mid=(Q['med']+Q['md'])/2
    table('DESI binned on KiDS mass',S,Q['med'],ok); table('DESI binned on LOGMSTAR',S,Q['md'],ok); table('DESI binned on mid',S,mid,ok)
    table('DESI all matched, LOGMSTAR',S,Q['md'],Q['md']>5)
    table('DESI mid, measured-redshift neighbours only do not add lenses',S,mid,ok&(Q['best_all']>0))
    json.dump(res,open(HERE+'part1.json','w'),indent=1)
