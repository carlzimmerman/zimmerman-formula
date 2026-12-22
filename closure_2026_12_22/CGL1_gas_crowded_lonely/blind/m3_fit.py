import sys; sys.path.insert(0,'.')
from model import *; import time
if __name__=='__main__':
    t0=time.time(); d=load(); S=np.load(H+'stacks.npz'); aux=np.load(H+'aux.npz'); G=np.load(H+'gal.npz'); keep=np.zeros(len(d['z']),bool); keep[G['i'][aux['ok']]]=True; keep|=~d['red']
    print('virial balance: integral P dV over (1/3) integral g r dM')
    for f,Rg in ((1.75,250.),(6.05,400.),(6.05,1000.)):
        _,_,v=profile(f,10**11.05,Rg,9.3603e-11,.89); print('  f',f,'R_g',Rg,'ratio',round(v[0]/v[1],5))
    LINE={('CROWDED',9.3603e-11):(6.05,3.72,8.61),('LONELY',9.3603e-11):(1.75,.81,2.99),('CROWDED',1.1312e-10):(5.03,2.99,7.47),('LONELY',1.1312e-10):(1.40,.54,2.48)}
    TT={}
    for g in('CROWDED','LONELY'):
        w,_=weights(d,GROUPS[g],keep); H2=zmw(d,w)
        for a0 in(9.3603e-11,1.1312e-10):
            tg,lo,hi=LINE[g,a0]
            for Rg in(250.,400.,700.,1000.):
                T=table(H2,Rg,a0,COMP[g]); TT[f'{g}_{a0}_{Rg}']=T
                print(f'\n{g} a0 {a0} R_g {Rg:.0f}: model y/1e-8 at f={tg}:',np.round(mod(T,np.array(tg))/1e-8,2),' at f=1:',np.round(mod(T,np.array(1.))/1e-8,2))
                for m,mn in enumerate(('dust-cleaned','standard')):
                    for s in(0,1):
                        y,C=S[f'{g}_{m}_{s}_T'][:4],S[f'{g}_{m}_{s}_C'][:4,:4]; row=f'   {mn:12s} set {s+1}'
                        for nm,c in(('U',False),('C',True)):
                            f,a,b,c2,k,fg,cc=fit(y,C,T,c); word='BELOW' if b<tg else 'ABOVE' if a>tg else 'AROUND'
                            dt=cc[np.abs(fg-tg).argmin()]-c2
                            row+=f' | {nm}: f {f:6.2f} [{a:6.2f},{b:6.2f}] chi2 {c2:5.2f}'+(f' const {k/1e-8:6.2f}' if c else '')+f' dchi2(target) {dt:6.2f} {word}'
                        print(row)
    np.savez(H+'tables.npz',**TT); print(round(time.time()-t0,1),'s')
