from replay import *
P=setup();np.save('P.npy',P,allow_pickle=True)
d=np.linalg.norm(P['x'],axis=1)
print('true pairs',P['n0'],'lone',len(d),'d hist',np.histogram(d,[0,.05,.1,.2,.35,.5,1,2,3,4])[0],'one a satellite',P['up'].mean())
print('median logM',np.median(np.log10(P['M1'])),'m held can/alt at b=1e11',mheld(1e11,a0u('can')),mheld(1e11,a0u('alt')))
print('b/M',np.percentile(P['b1']/P['M1'],[5,50,95]))
