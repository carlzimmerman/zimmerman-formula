"""the page's halo with 20 times the ordinary matter. python3 -W ignore -B x20.py"""
import review as R, numpy as np
for f in R.AK:
    M,L,I=R.sample(f,6.3,.5,0.,0); q=np.exp(R.fixes(f,0.,M,L)["page"][:,12]); s=np.argsort(abs(np.log(I[:,0]/20))+9*(I[:,4]<1))[:4]
    for i in s: print(f,"6.3 per Mpc, theta 0.5, y 0: X %.1f core %.0f shell %.0f end %.0f mass inside 80 kpc %.2f"%(*I[i,:4],q[i]))
    print("  smallest X that has a shell: %.1f"%I[I[:,2]>0,0].min())
