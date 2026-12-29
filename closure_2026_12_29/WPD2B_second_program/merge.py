from lib2 import *
import glob,sys
for D in glob.glob(EXT+'/tab_*'):
    for f in glob.glob(D+'/Pb_*_0.npy'):
        nm=f.split('Pb_')[1][:-6]; q=[np.load(f'{D}/Pb_{nm}_{b}.npy') for b in range(4)]; P=np.empty((n,q[0].shape[1]))
        for b in range(4): P[SBIN==b]=q[b]
        np.save(f'{D}/P_{nm}.npy',P); print(D[-4:],nm,P.shape,P.min().round(3),P.max().round(4))
