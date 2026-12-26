from core import *
import sys
L=Lib(sys.argv[1]); T=L.t; print(sys.argv[1],len(L.S),'size',np.percentile(T[:,0],[1,10,50,90,99]).round(2),'mass',np.percentile(T[:,1],[1,10,50,90,99]).round(0))
