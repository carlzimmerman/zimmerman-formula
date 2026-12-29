import sys; from lib2 import *
# build.py tag outer family bin   |  build.py acc
if sys.argv[1]=='acc': np.save(EXT+'/acc.npy',acc_matrix()); sys.exit()
tag,outer,fam,b=sys.argv[1],float(sys.argv[2]),sys.argv[3],int(sys.argv[4]); D=os.path.join(EXT,'tab_'+tag); os.makedirs(D,exist_ok=True)
law=fam.split('_')[0]; f=1+float(fam.split('_')[1])/100 if '_' in fam else 1.
T=table(law,PULL if law=='newt' else MULT*f,b,outer,100+b); np.save(f'{D}/{fam}_{b}.npy',T)
q=np.flatnonzero(SBIN==b); A=np.load(EXT+'/acc.npy',mmap_mode='r')[q]; np.save(f'{D}/Pb_{fam}_{b}.npy',A@T)
