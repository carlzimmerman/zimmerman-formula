from core import *
A=pd.read_pickle('apertif.pkl'); BAD='AHCJ021623.5+320013'; B2='AHCJ122607.7+581914'
g=A[A.name==B2].iloc[0]; print('second odd one: x %.2f tilt %.1f atlas tilt %.1f, in the 50-75 cut: %s'%(g.mg-g.ms-usual(np.log10(10**g.ms+10**g.mg)),g.inc,g.inop,(50<=g.inc<=75) and abs(g.inc-g.inop)<=10))
src=open('61_lean.py').read(); src=src[:src.index('sel=(C.inc')].replace("range(40)","range(60)"); exec(src)
print('in calibration table:',C.name.eq(BAD).sum(),'in the listed ids:',C[C.name==BAD].used.tolist(),'x',C[C.name==BAD].x.round(2).tolist(),'spread of x with',round(C.x.std(),2),'without',round(C[C.name!=BAD].x.std(),2))
sel=(C.inc>=45)&(C.inc<=80)&(C.eW<.1*C.W50)&(C.snr>=15)&(C.mt>9)&(C.mt<11.5)&(C.name!=BAD); k=(C.inop>=45)&(C.inop<=80); k2=k&(np.abs(C.inc-C.inop)<=10)
ml(C[sel],label='WITHOUT: all, weighted'); ml(C[sel&C.used],label='WITHOUT: listed, weighted'); ml(C[sel&C.used&k],inc='inop',tilt=4,label='WITHOUT: listed, ATLAS tilt'); ml(C[sel&C.used&k2],label='WITHOUT: tilts agree, gas tilt'); ml(C[sel&C.used&k2],inc='inop',tilt=4,label='WITHOUT: tilts agree, ATLAS tilt')
