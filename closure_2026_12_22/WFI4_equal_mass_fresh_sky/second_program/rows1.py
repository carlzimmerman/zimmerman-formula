from run import *
ROWS=[('base',{}),('area 2600',dict(area1=2600.)),('area 3000',dict(area1=3000.)),('0.1 dex more scatter',dict(scat=.1)),('0.2 dex more scatter',dict(scat=.2)),('lone by 0 dex',dict(iso=0.)),('lone by 0.3 dex',dict(iso=.3)),('Wisconsin star masses',dict(lw=True)),
('no close pairs lost',dict(close=0.)),('all close pairs lost',dict(close=1.)),('redshift errors 0',dict(zerr=0.)),('redshift errors 30',dict(zerr=30.)),('spectra without a warning',dict(warn=True)),('companions heavier by 0.2',dict(lcadd=.2)),('draw 2',dict(seed=2)),('draw 3',dict(seed=3)),('draw 4',dict(seed=4)),
('X box lengths as at redshift 0.065',dict(aobs=.939)),('X true star mass of the box',dict(true=True)),('X 6 of 100 box labels wrong',dict(flip=.06)),('X no one lost',dict(anyloss=0.,close=0.)),('X companions at 60 to 300 kpc',dict(rmin=60.)),('X draw 5',dict(seed=5)),('X draw 6',dict(seed=6)),('X draw 7',dict(seed=7))]
if __name__=='__main__':
    w={'fresh':1,'old':2}[sys.argv[1]]; D=loadsky(); out={}
    with get_context('spawn').Pool(3) as pool:
        for nm,k in ROWS:
            print('##',nm); R=analyse(w,cfg1(**k),pool,D,verbose=False); out[nm]=R; pickle.dump(out,open('rows_%s_A1.pkl'%sys.argv[1],'wb'))
