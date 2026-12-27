"""the words for every made-up sky, from the saved pieces"""
from core import *
for f in sorted(glob.glob(EXT+'/mock_*.pkl')):
    z=pickle.load(open(f,'rb')); print('TRUTH',f.split('mock_')[-1][:-4],'strangers 1 in 25' if int(f[-5])<3 else 'no strangers',end=' | '); words(z['c'],z['Y'],z['V'],z['asked'])
