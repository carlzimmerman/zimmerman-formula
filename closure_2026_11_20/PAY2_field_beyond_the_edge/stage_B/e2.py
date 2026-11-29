import mpmath as mp, numpy as np, sys
sys.argv=['x']; 
mp.mp.dps=30
def E(X):
    X=mp.mpf(X); rt=mp.sqrt(X*(1+X))
    def fi(r):
        s=mp.sqrt(1+4*r*r); w=2/(s+1); omw=(4*r*r/(s+1))/(s+1)
        return (-w-mp.log(omw))*r*r
    fo=lambda r: (-X/r**2-mp.log1p(-X/r**2))*r*r
    return mp.quad(fi,[0,mp.mpf('0.1'),1,rt])+mp.quad(fo,[rt,2*rt,10*rt,mp.inf])
for X in ['5.41','59.5']: print(X, mp.nstr(E(X),12))
exec(open('blind.py').read().split('amps=')[0].split("for X in ['5.41'")[0].replace("mp.mp.dps=30",""))
import blind
