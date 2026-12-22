from runlib import *
s=build()
m60=run(s,60,seed=60,label="main, 60 made-up samples (letter of the rule)")
m=run(s,1000,seed=1,label="main, 1000 made-up samples")
json.dump(dict(main60=m60,main=m),open(WORK+"res_main.json","w"),indent=1)
y,x,sig2,U=ingredients(("law",A0["canonical"]),s)
print("plain: mean y %+.4f median %+.4f sd %.4f mad-sd %.4f plain slope %+.4f"%(y.mean(),np.median(y),y.std(),1.4826*np.median(abs(y-np.median(y))),np.polyfit(x,y,1)[0]))
o=np.argsort(y); print("lowest"); 
for i in list(o[:10])+list(o[-10:]): print(s.name[i],"y %+.3f lm %.2f V %.0f+-%.0f inc %.0f nr %d fg %.2f r/Rd %.1f ba %.2f gr %.2f sep %.0f"%(y[i],x[i]+10,s.V[i],s.eV[i],s.inc[i],s.nr[i],s.Mg[i]/(s.Mg[i]+s.Ms[i]),s.r[i]/s.Rd[i],s.ba[i],s.gr[i],s.sep[i]))
np.savez(WORK+"resid.npz",y=y,x=x,sig2=sig2)
