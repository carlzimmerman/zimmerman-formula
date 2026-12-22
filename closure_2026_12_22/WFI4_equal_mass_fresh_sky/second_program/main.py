from run import *
if __name__=='__main__':
    w={'fresh':1,'old':2}[sys.argv[1]]; t=time.time(); D=loadsky()
    with get_context('spawn').Pool(3) as pool:
        print('==',sys.argv[1]); c=cfg1() if 'A1' in sys.argv else cfg(); R=analyse(w,c,pool,D)
        for sh in (6000.,-6000.):
            S=sky(D,w,c,shift=sh); H=skyhist(S).sum((0,1,2,4)); print(' partners shifted by',sh,': pairs by shell',H.sum(1).astype(int),'share of the innermost 300 km/s over even',(H[:,:12].sum(1)/(H.sum(1)*.2)).round(2))
    pickle.dump(R,open('R_%s.pkl'%'_'.join(sys.argv[1:]),'wb')); print('time %.0f s'%(time.time()-t))
