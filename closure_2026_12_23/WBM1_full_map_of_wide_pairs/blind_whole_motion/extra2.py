# extra row: hidden stars with other mass ratios (0.6..1 only), to see how B leans on the assumed population
from extra import *
lib2=wobble_lib('heavy',seed=9); T2=tables(D_,lib2,seed=79); show('hidden stars all of mass ratio 0.6-1',Fit(D_,T2,a0,mask=ok))
