import numpy as np
src=open('blind.py').read().split('amps=')[0].split("for X in ['5.41'")[0]
src=src+open('blind.py').read().split('amps=')[0].split("print('X',X,'r_t',mp.nstr(mp.sqrt(X*(1+X)),10),'E[P_G]',mp.nstr(Eref(X),12))")[1]
exec(src)
from scipy.integrate import quad
X=5.41; rt=np.sqrt(X*(1+X))
for n in [72,120,180]:
    g0=grid
    def grid(x0,R,n=n,g0=g0): return g0(x0,R,n)
    lin,out=run(X,[rt,0,0],0.4*rt,'swirl_r',[0,0,0],[0.01])
    print(n,'lin',lin,'dE(+.01),dE(-.01)',out)
    grid=g0
# scipy cross-check of outer E
fo=lambda r:(-X/r**2-np.log1p(-X/r**2))*r*r
fi=lambda r:(lambda s:(-2/(s+1)-np.log(4*r*r/(s+1)**2))*r*r)(np.sqrt(1+4*r*r))
print('scipy E', quad(fi,0,rt,limit=200,epsabs=1e-13)[0]+quad(fo,rt,np.inf,limit=200,epsabs=1e-13)[0])
