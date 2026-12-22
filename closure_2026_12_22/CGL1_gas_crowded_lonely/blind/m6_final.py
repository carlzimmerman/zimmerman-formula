import sys; sys.path.insert(0,'.')
from model import *; from scipy.stats import chi2 as X2; from scipy.spatial import cKDTree; import warnings; warnings.filterwarnings('ignore')
if __name__=='__main__':
    d=load(); S=np.load(H+'stacks.npz'); HV=np.load(H+'halves.npz'); TT=np.load(H+'tables.npz')
    LINE={('CROWDED',9.3603e-11):(6.05,3.72,8.61),('LONELY',9.3603e-11):(1.75,.81,2.99),('CROWDED',1.1312e-10):(5.03,2.99,7.47),('LONELY',1.1312e-10):(1.40,.54,2.48)}
    print('FINAL f TABLE, 8 empties per galaxy (both sets). p = chance of a chi2 this bad. word compares the range with the needed f; band = overlap with the acceptable band')
    for a0 in(9.3603e-11,1.1312e-10):
        for g in('CROWDED','LONELY'):
            tg,lo,hi=LINE[g,a0]
            for m,mn in((0,'dust-cleaned'),(1,'standard')):
                y,C=HV[f'{g}|all z|{m}|T'][:4],HV[f'{g}|all z|{m}|C'][:4,:4]; print(f'{g} a0 {a0} {mn} need {tg} ({lo} to {hi})')
                for Rg in(250.,400.,700.,1000.):
                    T=TT[f'{g}_{a0}_{Rg}']; row=f'   R_g {Rg:5.0f}'
                    for nm,c in(('U',False),('C',True)):
                        f,a,b,c2,k,fg,cc=fit(y,C,T,c); assert np.isfinite(cc).all(); dt=cc[np.abs(fg-tg).argmin()]-c2
                        word='BELOW' if b<tg else 'ABOVE' if a>tg else 'AROUND'; band='misses band' if b<lo or a>hi else 'touches band'
                        row+=f' | {nm} {f:6.2f} [{a:6.2f},{b:6.2f}] chi2 {c2:5.1f} p {X2.sf(c2,3-c):.0e} dchi2(need) {dt:5.1f} {word}, {band}'
                    m1=mod(T,fg)[:,0]; e=np.sqrt(C[0,0]); q=np.abs(m1-y[0])<=2*e; f1=fg[np.abs(m1-y[0]).argmin()]
                    row+=f' | ring 1 alone {f1:6.2f} [{fg[q][0] if q.any() else np.nan:6.2f},{fg[q][-1] if q.any() else np.nan:6.2f}]'; print(row)
    print('HALVES, a0 9.3603e-11, dust-cleaned (tables of the full group)')
    for g in('CROWDED','LONELY'):
        for nm in('lower half dropped (z>0.33)','upper half dropped (z<0.33)'):
            c0=(d['z']>.33) if 'lower' in nm else (d['z']<=.33); keep=np.ones(len(d['z']),bool); w,_=weights(d,GROUPS[g],keep); H2=zmw(d,w*c0)
            for Rg in(400.,1000.):
                T=table(H2,Rg,9.3603e-11,COMP[g]); y,C=HV[f'{g}|{nm}|0|T'][:4],HV[f'{g}|{nm}|0|C'][:4,:4]; r=[fit(y,C,T,c) for c in(0,1)]
                print(f'  {g} {nm} R_g {Rg:.0f}: '+' | '.join(f'{n} {x[0]:.2f} [{x[1]:.2f},{x[2]:.2f}] chi2 {x[3]:.1f}' for n,x in zip('UC',r)))
    # is the catalogue itself cut on massive neighbours?
    r=lambda a,b:np.c_[np.cos(b)*np.cos(a),np.cos(b)*np.sin(a),np.sin(b)]; X=r(np.radians(d['ra']),np.radians(d['dec'])); t=cKDTree(X)
    pr=t.query_pairs(.012,output_type='ndarray'); th=2*np.arcsin(np.linalg.norm(X[pr[:,0]]-X[pr[:,1]],axis=1)/2); zz=d['z'][pr]; Mz=zz.mean(1); sep=th*DA(Mz)
    b=np.arange(0,3001,250); ar=np.diff(b**2.)
    for lo,hi in((0,.02),(.02,.05),(.05,.1),(.1,.2)):
        dz=np.abs(zz[:,0]-zz[:,1]); q=(dz>=lo)&(dz<hi)&(Mz>.2); h=np.histogram(sep[q],b)[0]/ar; print(f'catalogue pairs |dz| {lo}-{hi}: density per 250 kpc ring over that at 2000-3000:',np.round(h/h[8:].mean(),3))
